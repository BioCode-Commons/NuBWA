#include "bgzf_writer.h"

#include <libdeflate.h>
#include <algorithm>
#include <condition_variable>
#include <cstdarg>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

[[noreturn]] void bam_fatal(const char *format, ...)
{
    // The writer may be blocked in fwrite. Exit without flushing stdio.
    va_list args;
    va_start(args, format);
    fprintf(stderr, "[E::BAM] ");
    vfprintf(stderr, format, args);
    va_end(args);
    fputc('\n', stderr);
    std::_Exit(EXIT_FAILURE);
}

namespace {

constexpr size_t block_size = 65536;
constexpr size_t payload_size = 65280; // A stored deflate block also fits.
constexpr unsigned char header[] = {
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 'B', 'C', 2, 0, 0, 0
};
constexpr unsigned char eof_block[] = {
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 'B', 'C', 2, 0, 27, 0,
    3, 0, 0, 0, 0, 0, 0, 0, 0, 0
};

void put_le(unsigned char *out, uint32_t value, unsigned bytes)
{
    for (unsigned i = 0; i < bytes; ++i)
        out[i] = value >> (8 * i);
}

struct Block {
    unsigned char input[payload_size];
    unsigned char output[block_size];
    size_t size = 0;
    size_t compressed_size = 0;
    bool done = false;

    void compress(libdeflate_compressor *compressor)
    {
        memcpy(output, header, sizeof(header));
        unsigned char *payload = output + sizeof(header);
        size_t deflated = compressor
            ? libdeflate_deflate_compress(compressor, input, size, payload, block_size - sizeof(header) - 8)
            : 0;
        if (!deflated) {
            payload[0] = 1; // Final, uncompressed DEFLATE block.
            put_le(payload + 1, size, 2);
            put_le(payload + 3, ~size, 2);
            memcpy(payload + 5, input, size);
            deflated = size + 5;
        }
        compressed_size = sizeof(header) + deflated + 8;
        put_le(output + 16, compressed_size - 1, 2);
        put_le(payload + deflated, libdeflate_crc32(0, input, size), 4);
        put_le(payload + deflated + 4, size, 4);
    }
};

void write_bytes(FILE *output, const void *data, size_t size)
{
    if (fwrite(data, 1, size, output) != size)
        bam_fatal("BGZF output write failed");
}

} // namespace

struct BgzfWriter::State {
    FILE *output;
    std::vector<Block> blocks;
    std::vector<std::thread> workers;
    std::mutex mutex;
    std::condition_variable changed;
    size_t submitted = 0, claimed = 0, written = 0;
    bool stop = false;

    State(FILE *fp, int level, int n_workers) : output(fp), blocks(2 * n_workers + 1)
    {
        workers.reserve(n_workers);
        try {
            for (int i = 0; i < n_workers; ++i)
                workers.emplace_back([this, level] { compress_blocks(level); });
        } catch (...) {
            join();
            throw;
        }
    }

    ~State() { join(); }

    void join()
    {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stop = true;
        }
        changed.notify_all();
        for (auto &worker : workers)
            worker.join();
        workers.clear();
    }

    void compress_blocks(int level)
    {
        auto *compressor = libdeflate_alloc_compressor(level);
        if (!compressor) bam_fatal("could not allocate a BGZF compressor");
        for (;;) {
            std::unique_lock<std::mutex> lock(mutex);
            changed.wait(lock, [this] { return claimed < submitted || stop; });
            if (claimed == submitted) break;
            auto &block = blocks[claimed++ % blocks.size()];
            lock.unlock();
            block.compress(compressor);
            lock.lock();
            block.done = true;
            lock.unlock();
            changed.notify_all();
        }
        libdeflate_free_compressor(compressor);
    }

    void drain(bool wait)
    {
        std::unique_lock<std::mutex> lock(mutex);
        while (written < submitted) {
            auto &block = blocks[written % blocks.size()];
            if (wait) changed.wait(lock, [&block] { return block.done; });
            if (!block.done) break;
            lock.unlock();
            write_bytes(output, block.output, block.compressed_size);
            block.size = 0;
            lock.lock();
            block.done = false;
            ++written;
            wait = false;
        }
    }

    void submit()
    {
        {
            std::lock_guard<std::mutex> lock(mutex);
            ++submitted;
        }
        changed.notify_all();
        drain(submitted - written == blocks.size());
    }
};

BgzfWriter::BgzfWriter(FILE *output, int level, int workers)
    : state_(new State(output, level, workers))
{}

BgzfWriter::~BgzfWriter() = default;

void BgzfWriter::write(const void *data, size_t size)
{
    auto *source = static_cast<const unsigned char *>(data);
    while (size) {
        auto &block = state_->blocks[state_->submitted % state_->blocks.size()];
        const size_t count = std::min(size, payload_size - block.size);
        memcpy(block.input + block.size, source, count);
        block.size += count;
        source += count;
        size -= count;
        if (block.size == payload_size) state_->submit();
    }
}

void BgzfWriter::finish()
{
    auto &state = *state_;
    if (state.blocks[state.submitted % state.blocks.size()].size) state.submit();
    while (state.written < state.submitted) state.drain(true);
    state.join();
    write_bytes(state.output, eof_block, sizeof(eof_block));
    if (fflush(state.output) != 0 || ferror(state.output)) bam_fatal("BGZF output flush failed");
}

struct BgzfRangeWriter::State {
    State(FILE *fp, std::vector<char> *buffer, int level, uint64_t offset)
        : output(fp), buffer(buffer), offset(offset), compressor(level ? libdeflate_alloc_compressor(level) : nullptr,
                                                libdeflate_free_compressor)
    {
        if (level && !compressor) throw std::bad_alloc();
    }

    void flush()
    {
        if (!block.size) return;
        block.compress(compressor.get());
        if (buffer) {
            const auto *begin = reinterpret_cast<const char *>(block.output);
            buffer->insert(buffer->end(), begin, begin + block.compressed_size);
        } else if (fwrite(block.output, 1, block.compressed_size, output) != block.compressed_size) {
            throw std::runtime_error("could not write BAM range");
        }
        offset += block.compressed_size;
        if (offset >= (1ULL << 48)) throw std::runtime_error("BAM exceeds BGZF offset range");
        block.size = 0;
    }

    FILE *output;
    std::vector<char> *buffer;
    uint64_t offset;
    std::unique_ptr<libdeflate_compressor, decltype(&libdeflate_free_compressor)> compressor;
    Block block;
};

BgzfRangeWriter::BgzfRangeWriter(FILE *output, int level, uint64_t compressed_offset)
    : state(std::make_unique<State>(output, nullptr, level, compressed_offset))
{}

BgzfRangeWriter::BgzfRangeWriter(std::vector<char> &output, int level)
    : state(std::make_unique<State>(nullptr, &output, level, 0))
{}

BgzfRangeWriter::~BgzfRangeWriter() = default;

void BgzfRangeWriter::write(const char *data, size_t size)
{
    while (size) {
        auto &block = state->block;
        const size_t count = std::min(size, payload_size - block.size);
        memcpy(block.input + block.size, data, count);
        block.size += count;
        data += count;
        size -= count;
        if (block.size == payload_size) state->flush();
    }
}

uint64_t BgzfRangeWriter::virtual_offset() const
{
    return (state->offset << 16) | state->block.size;
}

uint64_t BgzfRangeWriter::finish()
{
    state->flush();
    if (state->output && fwrite(eof_block, 1, sizeof(eof_block), state->output) != sizeof(eof_block))
        throw std::runtime_error("could not finish BAM range");
    return state->offset;
}
