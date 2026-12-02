#include "sra_reader.h"
#include "run_trace.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <charconv>
#include <climits>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <utility>
#include <vector>

#include <insdc/sra.h>
#include <klib/namelist.h>
#include <klib/rc.h>
#include <vdb/cursor.h>
#include <vdb/database.h>
#include <vdb/manager.h>
#include <vdb/table.h>
#include <vdb/vdb-priv.h>
#include <vfs/manager.h>
#include <vfs/path.h>

namespace {

template<class T, rc_t (*Release)(const T *)>
struct VdbRelease {
    void operator()(const T *value) const { Release(value); }
};
using Manager = std::unique_ptr<const VDBManager, VdbRelease<VDBManager, VDBManagerRelease>>;
using Database = std::unique_ptr<const VDatabase, VdbRelease<VDatabase, VDatabaseRelease>>;
using Table = std::unique_ptr<const VTable, VdbRelease<VTable, VTableRelease>>;
using Names = std::unique_ptr<KNamelist, VdbRelease<KNamelist, KNamelistRelease>>;
using Path = std::unique_ptr<VPath, VdbRelease<VPath, VPathRelease>>;
using VfsManager = std::unique_ptr<VFSManager, VdbRelease<VFSManager, VFSManagerRelease>>;
using Cursor = std::unique_ptr<const VCursor, VdbRelease<VCursor, VCursorRelease>>;

void check(rc_t rc, const char *operation)
{
    if (rc) throw std::runtime_error(std::string(operation) + " (VDB error " + std::to_string(rc) + ")");
}

Table open_table(const char *path)
{
    const VDBManager *manager = nullptr;
    check(VDBManagerMakeRead(&manager, nullptr), "open VDB manager");
    Manager mgr(manager);
    // Keep VDB page-map decoding on the reader's own cursor threads.
    static std::once_flag synchronous_page_maps;
    std::call_once(synchronous_page_maps, [manager] {
        check(VDBManagerDisablePagemapThread(manager), "disable VDB page-map threads");
    });
    const VTable *table = nullptr;
    const VDatabase *database = nullptr;
    if (VDBManagerOpenDBRead(manager, &database, nullptr, "%s", path) == 0) {
        Database db(database);
        KNamelist *names = nullptr;
        check(VDatabaseListTbl(database, &names), "list SRA tables");
        Names owned_names(names);
        if (KNamelistContains(names, "PRIMARY_ALIGNMENT") && KNamelistContains(names, "REFERENCE"))
            throw std::runtime_error("direct cSRA input is unsupported; use nubwa mem-sra or fasterq-dump --split-3");
        check(VDatabaseOpenTableRead(database, &table, "SEQUENCE"), "open SEQUENCE table");
    } else {
        check(VDBManagerOpenTableRead(manager, &table, nullptr, "%s", path), "open SRA table");
    }
    return Table(table);
}

template<class T>
struct Cell {
    const T *data;
    uint32_t count;
};

constexpr size_t decoded_chunk_bytes = 16u << 20;

class Decoder {
public:
    Decoder(const VTable *table, bool comments) : comments_(comments)
    {
        const VCursor *cursor = nullptr;
        check(VTableCreateCachedCursorRead(table, &cursor, 10u << 20), "create VDB cursor");
        cursor_.reset(cursor);
        check(VCursorAddColumn(cursor, &read_, "READ"), "add READ");
        check(VCursorAddColumn(cursor, &quality_, "QUALITY"), "add QUALITY");
        check(VCursorAddColumn(cursor, &start_, "READ_START"), "add READ_START");
        check(VCursorAddColumn(cursor, &length_, "READ_LEN"), "add READ_LEN");
        check(VCursorAddColumn(cursor, &type_, "READ_TYPE"), "add READ_TYPE");
        if (comments) {
            const rc_t rc = VCursorAddColumn(cursor, &name_, "NAME");
            if (rc && GetRCState(rc) == rcNotFound) name_ = 0;
            else check(rc, "add NAME");
        }
        check(VCursorOpen(cursor), "open VDB cursor");
    }

    void range(int64_t &first, uint64_t &rows) const
    {
        check(VCursorIdRange(cursor_.get(), read_, &first, &rows), "get spot range");
    }

    size_t decode(int64_t row, const std::string &prefix, SraSpot &spot) const
    {
        auto start = cell<uint32_t>(row, start_);
        auto len = cell<uint32_t>(row, length_);
        auto type = cell<uint8_t>(row, type_);
        if (start.count != len.count || type.count != len.count)
            throw std::runtime_error("mismatched read metadata in spot " + std::to_string(row));

        auto bases = cell<char>(row, read_);
        auto quality = cell<uint8_t>(row, quality_);
        if (bases.count != quality.count)
            throw std::runtime_error("mismatched READ and QUALITY in spot " + std::to_string(row));

        std::array<uint32_t, 2> selected{};
        for (uint32_t i = 0; i < len.count; ++i) {
            const uint32_t offset = start.data[i], count = len.data[i];
            if (!count) continue;
            if (offset > bases.count || count > bases.count - offset)
                throw std::runtime_error("invalid read length in spot " + std::to_string(row));
            if (spot.count < selected.size() && (type.data[i] & SRA_READ_TYPE_BIOLOGICAL))
                selected[spot.count++] = i;
        }
        if (!spot.count) return 0;

        char row_digits[24];
        const auto end = std::to_chars(std::begin(row_digits), std::end(row_digits), row).ptr;
        const size_t digits = end - row_digits;
        Cell<char> name = name_ ? cell<char>(row, name_) : Cell<char>{nullptr, 0};
        const size_t name_size = prefix.size() + digits + 1;
        const size_t comment_room = comments_ ? size_t(name.count) + 24 : 0;
        size_t bytes = 0;
        for (unsigned mate = 0; mate < spot.count; ++mate) {
            const auto index = selected[mate];
            const uint32_t count = len.data[index];
            if (count > INT_MAX)
                throw std::runtime_error("invalid read length in spot " + std::to_string(row));
            bytes += name_size + 2 * (size_t(count) + 1) + comment_room;
        }
        if (bytes > decoded_chunk_bytes)
            throw std::runtime_error("decoded SRA spot exceeds 16 MiB in row " + std::to_string(row));

        for (unsigned mate = 0; mate < spot.count; ++mate) {
            const auto index = selected[mate];
            const uint32_t offset = start.data[index], count = len.data[index];
            auto &read = spot.reads[mate];
            read.name = static_cast<char *>(std::malloc(name_size + 2 * (size_t(count) + 1) + comment_room));
            if (!read.name) throw std::bad_alloc();
            std::memcpy(read.name, prefix.data(), prefix.size());
            std::memcpy(read.name + prefix.size(), row_digits, digits);
            read.name[name_size - 1] = '\0';
            read.seq = read.name + name_size;
            read.qual = read.seq + count + 1;
            read.l_seq = count;
            std::memcpy(read.seq, bases.data + offset, count);
            read.seq[count] = '\0';
            for (uint32_t i = 0; i < count; ++i)
                read.qual[i] = static_cast<char>(std::min<uint8_t>(quality.data[offset + i], 93) + 33);
            read.qual[count] = '\0';
            if (comments_) {
                read.comment = read.qual + count + 1;
                size_t comment_size = 0;
                if (name.count) {
                    std::memcpy(read.comment, name.data, name.count);
                    comment_size = name.count;
                    read.comment[comment_size++] = ' ';
                }
                std::snprintf(read.comment + comment_size, comment_room - comment_size,
                              "length=%u", count);
            }
        }
        return bytes;
    }

private:
    template<class T>
    Cell<T> cell(int64_t row, uint32_t index) const
    {
        uint32_t bits, offset, count;
        const void *data;
        check(VCursorCellDataDirect(cursor_.get(), row, index, &bits, &data, &offset, &count),
              "read VDB cell");
        if (bits != 8 * sizeof(T) || offset)
            throw std::runtime_error("unexpected VDB cell type in spot " + std::to_string(row));
        return {static_cast<const T *>(data), count};
    }

    Cursor cursor_;
    bool comments_;
    uint32_t read_, quality_, start_, length_, type_, name_ = 0;
};

constexpr uint64_t spots_per_block = 16384;
using Block = std::vector<SraSpot>;

std::string run_prefix(const char *path)
{
    std::string_view run(path);
    run.remove_prefix(run.find_last_of('/') + 1);
    if (run.find_first_of(" \t\n\r\f\v") != std::string_view::npos)
        throw std::runtime_error("whitespace in SRA basename; rename the archive or use fasterq-dump");

    VFSManager *manager = nullptr;
    check(VFSManagerMake(&manager), "open VFS manager");
    VfsManager owned_manager(manager);
    VPath *vpath = nullptr;
    if (VFSManagerMakePath(manager, &vpath, "%s", path) == 0) {
        Path owned_path(vpath);
        VPath *accession = nullptr;
        if (VFSManagerExtractAccessionOrOID(manager, &accession, vpath) == 0) {
            Path owned_accession(accession);
            char buffer[1024];
            size_t count;
            check(VPathReadPath(accession, buffer, sizeof(buffer), &count), "read SRA accession");
            return std::string(buffer, count) + '.';
        }
    }
    // fasterq-dump falls back to the basename for files named without an accession.
    if (run.size() >= 4 && run.substr(run.size() - 4) == ".sra")
        run.remove_suffix(4);
    return std::string(run) + '.';
}

} // namespace

SraSpot::~SraSpot()
{
    for (auto &read : reads) std::free(read.name);
}

SraSpot::SraSpot(SraSpot &&other) noexcept
{
    *this = std::move(other);
}

SraSpot &SraSpot::operator=(SraSpot &&other) noexcept
{
    if (this == &other) return *this;
    for (unsigned i = 0; i < 2; ++i) {
        std::free(reads[i].name);
        reads[i] = std::exchange(other.reads[i], bseq1_t{});
    }
    count = std::exchange(other.count, 0);
    return *this;
}

struct SraReader::State {
    State(const char *path, unsigned threads, bool comments, RunTrace *trace)
        : prefix(run_prefix(path)), table(open_table(path)), pending(threads), trace(trace)
    {
        std::vector<Decoder> decoders;
        decoders.reserve(threads);
        for (unsigned i = 0; i < threads; ++i)
            decoders.emplace_back(table.get(), comments);
        decoders.front().range(first, rows);
        if (first < 0 || rows > uint64_t(INT64_MAX - first))
            throw std::runtime_error("invalid SRA spot range");

        try {
            for (unsigned i = 0; i < threads; ++i)
                workers.emplace_back([this, i, decoder = std::move(decoders[i])] {
                    decode(i, decoder);
                });
        } catch (...) {
            stop();
            throw;
        }
    }

    ~State() { stop(); }

    void stop()
    {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stopping = true;
        }
        ready.notify_all();
        for (auto &worker : workers) worker.join();
    }

    void decode(unsigned slot, const Decoder &decoder)
    {
        try {
            for (uint64_t offset = slot * spots_per_block; offset < rows;
                 offset += pending.size() * spots_per_block) {
                RunStage stage(trace, "decode", true, first + offset, slot);
                const uint64_t length = std::min(spots_per_block, rows - offset);
                Block block;
                block.reserve(length);
                size_t bytes = 0;
                for (uint64_t i = 0; i < length; ++i) {
                    if (stopping.load(std::memory_order_relaxed)) return;
                    SraSpot spot;
                    const size_t spot_bytes = decoder.decode(first + offset + i, prefix, spot);
                    if (spot_bytes > decoded_chunk_bytes - bytes) {
                        stage.finish();
                        if (!publish(slot, block)) return;
                        stage.begin(first + offset + i);
                        block.reserve(length - i);
                        bytes = 0;
                    }
                    bytes += spot_bytes;
                    block.push_back(std::move(spot));
                }
                stage.finish();
                if (!publish(slot, block)) return;
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex);
            if (!error) error = std::current_exception();
            stopping = true;
            ready.notify_all();
        }
    }

    bool publish(unsigned slot, Block &block)
    {
        std::unique_lock<std::mutex> lock(mutex);
        ready.wait(lock, [&] { return stopping || pending[slot].empty(); });
        if (stopping) return false;
        pending[slot].swap(block);
        ready.notify_all();
        return true;
    }

    bool next(SraSpot &spot)
    {
        if (index == current.size()) {
            if (consumed == rows) return false;
            const size_t slot = (consumed / spots_per_block) % pending.size();
            std::unique_lock<std::mutex> lock(mutex);
            ready.wait(lock, [&] { return error || !pending[slot].empty(); });
            if (error) std::rethrow_exception(error);
            current.swap(pending[slot]);
            pending[slot].clear();
            ready.notify_all();
            index = 0;
        }
        spot = std::move(current[index++]);
        ++consumed;
        return true;
    }

    std::string prefix;
    Table table;
    int64_t first = 0;
    uint64_t rows = 0;
    std::vector<Block> pending;
    RunTrace *const trace;
    std::mutex mutex;
    std::condition_variable ready;
    std::atomic<bool> stopping{false};
    std::exception_ptr error;
    std::vector<std::thread> workers;

    Block current;
    size_t index = 0;
    uint64_t consumed = 0;
};

SraReader::SraReader(const char *path, unsigned threads, bool comments, RunTrace *trace)
{
    if (threads == 0 || threads > MAX_THREADS)
        throw std::invalid_argument("invalid SRA decoder thread count");
    state_ = std::make_unique<State>(path, threads, comments, trace);
}

SraReader::~SraReader() = default;

bool SraReader::next(SraSpot &spot) { return state_->next(spot); }

bool SraReader::next_pair(bseq1_t (&reads)[2])
{
    SraSpot spot;
    while (next(spot)) {
        if (spot.count == 2) {
            for (unsigned i = 0; i < 2; ++i)
                reads[i] = std::exchange(spot.reads[i], bseq1_t{});
            return true;
        }
        orphans_ += spot.count == 1;
    }
    return false;
}
