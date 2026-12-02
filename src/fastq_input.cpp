#include "fastq_input.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <condition_variable>
#include <cstdlib>
#include <ctime>
#include <cstdint>
#include <cstring>
#include <mutex>
#include <new>
#include <system_error>
#include <thread>
#include <sys/stat.h>
#include <unistd.h>

#include "deflate_stream.h"
#include "gzip_member.h"
#include "nubwa_inflate.h"
#include "utils.h"

namespace {

constexpr size_t header_size = 18;
constexpr size_t max_block = 65536;
constexpr size_t block_count = 32;
constexpr size_t compressed_capacity = 4 * max_block;

// Streaming a plain gzip file: a producer thread decodes whole DEFLATE blocks
// into a ring of chunk buffers while the parser drains them.
constexpr size_t ring_slots = 16;
constexpr size_t chunk_bytes = 256u << 10;    // decoded bytes after which a chunk ends
constexpr size_t chunk_input = 256u << 10;    // compressed bytes after which a chunk ends
constexpr size_t block_capacity = 8u << 20;   // largest block decoded; others go to zlib
constexpr size_t input_capacity = 64u << 20;
constexpr size_t input_step = 4u << 20;

double thread_cpu_seconds()
{
    timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return double(ts.tv_sec) + double(ts.tv_nsec) * 1e-9;
}

using Decoder = std::unique_ptr<nubwa_inflate_decompressor, decltype(&nubwa_inflate_free)>;

Decoder make_decoder()
{
    return Decoder(nubwa_inflate_alloc(), nubwa_inflate_free);
}

unsigned little16(const unsigned char *p)
{
    return gzip_little16(p);
}

uint32_t little32(const unsigned char *p)
{
    return gzip_little32(p);
}

ssize_t read_at(int fd, void *buf, size_t size, off_t offset)
{
    ssize_t bytes;
    do {
        bytes = pread(fd, buf, size, offset);
    } while (bytes < 0 && errno == EINTR);
    return bytes;
}

bool gzip_header(const unsigned char *p)
{
    return p[0] == 31 && p[1] == 139 && p[2] == 8;
}

// Canonical BGZF with a single BC subfield. Other gzip headers go to zlib
// or the whole-member decoder.
bool bgzf_header(const unsigned char *p)
{
    return gzip_header(p) && p[3] == 4 && little16(p + 10) == 6 &&
           p[12] == 'B' && p[13] == 'C' && little16(p + 14) == 2;
}

// The decoder accepts exactly the members that zlib's inflate accepts.
bool decode(nubwa_inflate_decompressor *decoder, const unsigned char *input, size_t input_size,
            size_t header, unsigned char *output, size_t output_size)
{
    return gzip_member_decode([decoder](const void *in, size_t in_size, void *out, size_t out_size,
                                        size_t *used, size_t *produced) {
                                  return nubwa_inflate_deflate_ex(decoder, in, in_size, out, out_size,
                                                                  used, produced) == 0;
                              },
                              input, input_size, header, output, output_size);
}

enum class End { more, eof, fallback };

struct Block {
    size_t input_offset, input_size, output_offset, output_size;
    bool ok;
};

struct Batch {
    std::array<unsigned char, compressed_capacity> input;
    std::array<unsigned char, block_count * max_block> output;
    std::array<Block, block_count> blocks;
    size_t count = 0, bytes = 0;
    End end = End::more;

    void decode_range(nubwa_inflate_decompressor *decoder, size_t first, size_t last)
    {
        for (size_t i = first; i < last; ++i) {
            Block &b = blocks[i];
            b.ok = decode(decoder, input.data() + b.input_offset, b.input_size, header_size,
                          output.data() + b.output_offset, b.output_size);
        }
    }
};

} // namespace

struct FastqInput::State {
    explicit State(int fd) : fd(fd) {}
    ~State()
    {
        stop_producer();
        {
            std::lock_guard<std::mutex> lock(mutex);
            stopping = true;
        }
        work_ready.notify_all();
        for (unsigned i = 0; i < helpers; ++i) workers[i].join();
    }

    void stop_producer()
    {
        {
            std::lock_guard<std::mutex> lock(ring_mutex);
            producer_stop = true;
        }
        ring_changed.notify_all();
        if (producer.joinable()) producer.join();
    }

    bool init_bgzf(int threads)
    {
        if (!decoder) return false;
        banks[0].reset(new Batch);
        const unsigned wanted = threads >= 64 ? 2 : threads >= 32 ? 1 : 0;
        if (wanted) banks[1].reset(new Batch);
        for (; helpers < wanted; ++helpers) {
            auto worker_decoder = make_decoder();
            if (!worker_decoder) break;
            try {
                workers[helpers] = std::thread([this, index = helpers, d = std::move(worker_decoder)] {
                    worker(index, d.get());
                });
            } catch (const std::system_error &) {
                break;
            }
        }
        return true;
    }

    // One decoded chunk of a plain gzip stream. `end` is the state after it.
    struct Slot {
        std::unique_ptr<unsigned char[]> buffer;
        size_t offset = 0, size = 0;
        End end = End::more;
    };

    bool init_stream()
    {
        if (!decoder) return false;
        for (auto &slot : ring)
            slot.buffer.reset(new unsigned char[DeflateStream::window + block_capacity]);
        input.reset(new unsigned char[input_capacity]);
        chunk_limit = chunk_bytes;
        producer = std::thread([this] { produce(); });
        return true;
    }

    // Producer side. Returns the slot to fill, or null once the reader stops.
    Slot *acquire()
    {
        std::unique_lock<std::mutex> lock(ring_mutex);
        ring_changed.wait(lock, [&] { return producer_stop || published - released < ring_slots; });
        return producer_stop ? nullptr : &ring[published % ring_slots];
    }

    void publish(Slot &slot, size_t offset, size_t size, End end)
    {
        {
            std::lock_guard<std::mutex> lock(ring_mutex);
            slot.offset = offset;
            slot.size = size;
            slot.end = end;
            ++published;
        }
        ring_changed.notify_all();
    }


    // Makes at least `need` input bytes available at input_pos unless the file
    // ends first. Returns false on a read error.
    bool fill(size_t need)
    {
        while (input_end - input_pos < need && !input_eof) {
            if (input_end + input_step > input_capacity) {
                memmove(input.get(), input.get() + input_pos, input_end - input_pos);
                input_end -= input_pos;
                input_pos = 0;
            }
            const ssize_t bytes = read_at(fd, input.get() + input_end, input_step, file_offset);
            if (bytes < 0) return false;
            if (bytes == 0) input_eof = true;
            input_end += size_t(bytes);
            file_offset += bytes;
        }
        return true;
    }

    // Parses a gzip member header at input_pos; only FTEXT and FNAME may be set.
    bool member_header(size_t &size)
    {
        const unsigned char *p = input.get() + input_pos;
        const size_t left = input_end - input_pos;
        if (left < 10 + 2 + 8 || !gzip_header(p) || (p[3] & ~9) != 0) return false;
        size = 10;
        if (p[3] & 8) {
            const auto *nul = static_cast<const unsigned char *>(memchr(p + size, 0, left - size));
            if (!nul) return false;
            size = size_t(nul + 1 - p);
        }
        return left >= size + 2 + 8;
    }

    void produce()
    {
        try {
            run_producer();
        } catch (const std::bad_alloc &) {
            // Hand the input to zlib.
            Slot *slot = acquire();
            if (slot) publish(*slot, 0, 0, End::fallback);
        }
        producer_cpu = thread_cpu_seconds();
    }

    void run_producer()
    {
        DeflateStream stream(decoder.get());
        const size_t capacity = DeflateStream::window + block_capacity;
        const size_t needed = DeflateStream::input_needed(capacity, chunk_input) + 64;
        static_assert(input_capacity >= 2 * (DeflateStream::input_needed(DeflateStream::window + block_capacity, chunk_input) + 64),
                      "the input buffer must hold the lookahead twice");
        for (;;) {
            // One gzip member.
            size_t header = 0;
            if (!fill(needed) || !member_header(header)) return fail();
            input_pos += header;
            stream.begin();
            for (;;) {
                if (!fill(needed)) return fail();
                Slot *slot = acquire();
                if (!slot) return;
                const auto status = stream.decode(input.get() + input_pos, input_end - input_pos,
                                                  slot->buffer.get(), capacity, chunk_limit, chunk_input);
                if (status == DeflateStream::Status::error) return fail(slot);
                input_pos += stream.advance();
                if (status == DeflateStream::Status::more) {
                    publish(*slot, stream.data() - slot->buffer.get(), stream.size(), End::more);
                    continue;
                }
                // The CRC and size are known only now, so the last chunk waits for them.
                if (!fill(8) || input_end - input_pos < 8 || !stream.trailer_ok(input.get() + input_pos))
                    return fail(slot);
                input_pos += 8;
                if (!fill(1)) return fail(slot);
                const End end = input_pos == input_end && input_eof ? End::eof : End::more;
                publish(*slot, stream.data() - slot->buffer.get(), stream.size(), end);
                if (end == End::eof) return;
                break;
            }
        }
    }

    // The stream is not one the decoder takes. The parser replays the current
    // refill in zlib, which then reports whatever it finds.
    void fail(Slot *slot = nullptr)
    {
        if (!slot) slot = acquire();
        if (slot) publish(*slot, 0, 0, End::fallback);
    }

    // Parser side: moves to the next chunk.
    void next_chunk()
    {
        std::unique_lock<std::mutex> lock(ring_mutex);
        if (current) {
            ++released;
            current = false;
            ring_changed.notify_all();
        }
        ring_changed.wait(lock, [&] { return consumed != published; });
        Slot &slot = ring[consumed % ring_slots];
        ++consumed;
        current = true;
        data = slot.buffer.get() + slot.offset;
        available = slot.size;
        end = slot.end;
    }

    void frame(Batch &batch)
    {
        batch.count = batch.bytes = 0;
        const ssize_t bytes = read_at(fd, batch.input.data(), batch.input.size(), offset);
        batch.end = bytes == 0 ? End::eof : End::fallback;
        if (bytes <= 0) return;
        size_t pos = 0;
        while (batch.count < batch.blocks.size()) {
            const auto *member = batch.input.data() + pos;
            const size_t left = size_t(bytes) - pos;
            if (left < header_size || !bgzf_header(member)) break;
            const size_t size = size_t(little16(member + 16)) + 1;
            if (size < header_size + 8 || size > left) break;
            const size_t decoded = little32(member + size - 4);
            if (decoded > max_block) break;
            batch.blocks[batch.count++] = {pos, size, batch.bytes, decoded, false};
            batch.bytes += decoded;
            pos += size;
        }
        // Any unread bytes are reconsidered at the start of the next batch,
        // where a whole maximum-sized BGZF member fits.
        if (pos) batch.end = End::more;
        offset += pos;
    }

    void submit(Batch &batch)
    {
        frame(batch);
        if (!helpers) {
            batch.decode_range(decoder.get(), 0, batch.count);
            return;
        }
        if (!batch.count) return;
        {
            std::lock_guard<std::mutex> lock(mutex);
            job = &batch;
            pending = helpers;
            ++generation;
        }
        work_ready.notify_all();
    }

    void worker(unsigned index, nubwa_inflate_decompressor *d)
    {
        std::unique_lock<std::mutex> lock(mutex);
        size_t seen = 0;
        for (;;) {
            work_ready.wait(lock, [&] { return stopping || generation != seen; });
            if (stopping) return;
            seen = generation;
            Batch *batch = job;
            const size_t first = batch->count * index / helpers;
            const size_t last = batch->count * (index + 1) / helpers;
            lock.unlock();
            batch->decode_range(d, first, last);
            lock.lock();
            if (--pending == 0) work_done.notify_one();
        }
    }

    void next()
    {
        if (producer.joinable()) return next_chunk();
        if (!started) {
            submit(*banks[bank]);
            started = true;
        }
        Batch &batch = *banks[bank];
        if (helpers && batch.count) {
            std::unique_lock<std::mutex> lock(mutex);
            work_done.wait(lock, [&] { return pending == 0; });
        }
        end = batch.end;
        available = batch.bytes;
        for (size_t i = 0; i < batch.count; ++i) {
            if (!batch.blocks[i].ok) {
                available = batch.blocks[i].output_offset;
                end = End::fallback;
                break;
            }
        }
        data = batch.output.data();
        if (helpers) bank ^= 1;
        if (end == End::more) {
            if (helpers) submit(*banks[bank]);
            else started = false;
        }
    }

    int read(gzFile fallback, unsigned char *output, unsigned length)
    {
        unsigned copied = 0;
        while (copied < length) {
            if (!available) {
                if (end == End::fallback) {
                    // Replay the entire kseq refill in zlib, even if it started
                    // in a validated block. zlib reports errors at read boundaries.
                    if (!using_zlib && delivered && gzseek(fallback, delivered, SEEK_SET) != delivered)
                        _err_fatal_simple("gzread", "could not seek input for zlib fallback");
                    using_zlib = true;
                    return err_gzread(fallback, output, length);
                }
                if (end == End::eof) break;
                next();
                continue;
            }
            const size_t bytes = std::min(size_t(length - copied), available);
            memcpy(output + copied, data, bytes);
            data += bytes;
            available -= bytes;
            copied += bytes;
        }
        delivered += copied;
        return copied;
    }

    const int fd;
    Decoder decoder = make_decoder();
    std::unique_ptr<Batch> banks[2];
    off_t offset = 0;
    unsigned bank = 0;
    bool started = false;

    const unsigned char *data = nullptr;
    size_t available = 0;
    End end = End::more;
    z_off_t delivered = 0;
    bool using_zlib = false;

    // Plain gzip streaming. ring_mutex guards published, released, producer_stop
    // and the slots' published fields.
    std::array<Slot, ring_slots> ring;
    std::unique_ptr<unsigned char[]> input;
    size_t input_pos = 0, input_end = 0, chunk_limit = chunk_bytes;
    off_t file_offset = 0;
    bool input_eof = false;
    std::thread producer;
    std::mutex ring_mutex;
    std::condition_variable ring_changed;
    size_t published = 0, released = 0, consumed = 0;
    bool producer_stop = false, current = false;
    double producer_cpu = 0, producer_wait = 0, consumer_wait = 0;

    std::mutex mutex;
    std::condition_variable work_ready, work_done;
    std::thread workers[2];
    unsigned helpers = 0, pending = 0;
    size_t generation = 0;
    bool stopping = false;
    Batch *job = nullptr;
};

FastqInput::FastqInput(int fd, int threads)
{
    struct stat st;
    unsigned char header[header_size];
    if (fd <= STDIN_FILENO || fstat(fd, &st) != 0 || !S_ISREG(st.st_mode) ||
        lseek(fd, 0, SEEK_CUR) != 0 || read_at(fd, header, sizeof(header), 0) != sizeof(header) ||
        !gzip_header(header)) return;

    try {
        auto candidate = std::make_unique<State>(fd);
        // The member decoder does not check the optional gzip header CRC. Keep uncommon
        // header flags on the zlib path, including FHCRC and non-BGZF FEXTRA.
        if (bgzf_header(header) ? candidate->init_bgzf(threads) :
            (header[3] & ~9) == 0 && candidate->init_stream())
            state = std::move(candidate);
    } catch (const std::bad_alloc &) {
        // Input is still at its original position for zlib.
    } catch (const std::system_error &) {
        // The optional worker synchronization could not be initialized.
    }
}

FastqInput::~FastqInput() = default;

double FastqInput::decode_cpu_seconds()
{
    if (!state) return 0;
    state->stop_producer();
    return state->producer_cpu;
}


bool FastqInput::clean_eof() const
{
    return state && !state->using_zlib && state->end == End::eof && !state->available;
}

int FastqInput::refill(void *context, gzFile fallback, void *output, unsigned length)
{
    return static_cast<FastqInput *>(context)->state->read(fallback, static_cast<unsigned char *>(output), length);
}
