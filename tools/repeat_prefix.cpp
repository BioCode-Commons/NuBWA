#include "repeat_prefix.h"
#include "cross_witness_binding.h"
#include "publish_file.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <cstring>
#include <string>
#include <thread>
#include <vector>
#include <sys/statvfs.h>

namespace fs = std::filesystem;
using namespace repeat_prefix;
using Clock = std::chrono::steady_clock;

static void require(bool good, const char *why)
{
    if (!good) throw std::runtime_error(why);
}

class File {
    int fd_;

public:
    explicit File(int fd) : fd_(fd) { require(fd >= 0, "cannot open file"); }
    File(const File &) = delete;
    File &operator=(const File &) = delete;
    ~File() { close(fd_); }
    int get() const { return fd_; }

    void transfer(void *p, size_t bytes, bool write_mode) {
        auto *data = static_cast<uint8_t *>(p);
        while (bytes) {
            ssize_t count = write_mode ? write(fd_, data, bytes) : read(fd_, data, bytes);
            if (count < 0 && errno == EINTR) continue;
            require(count > 0, write_mode ? "cannot write file" : "truncated file");
            data += count;
            bytes -= count;
        }
    }
    void read_exact(void *p, size_t bytes) { transfer(p, bytes, false); }
    void write_all(const void *p, size_t bytes) { transfer(const_cast<void *>(p), bytes, true); }
};

static uint64_t get_bytes(const uint8_t *p, int n)
{
    uint64_t value = 0;
    memcpy(&value, p, n);
    return value;
}

static void put_bytes(uint8_t *p, uint64_t value, int n)
{
    memcpy(p, &value, n);
}

struct Input {
    const std::string fm_path, text_path;
    Mapping fm, indexed_text;
    struct stat fm_stat{}, text_stat{};
    uint64_t rows, sentinel, first[5];
    const uint8_t *tiles, *sample_hi, *sample_lo, *text;

    explicit Input(const char *prefix)
        : fm_path(std::string(prefix) + ".bwt.2bit.64"),
          text_path(std::string(prefix) + ".0123")
    {
        require(fm.open(fm_path.c_str(), &fm_stat) &&
                indexed_text.open(text_path.c_str(), &text_stat), "cannot map index and indexed text");
        require(fm.size() >= 56, "truncated FM index");
        rows = get_bytes(fm.data(), 8);
        require(rows == indexed_text.size() + 1 && rows <= 0x7fffffffffULL, "invalid row count");
        const uint64_t checkpoints = (rows / 64 + 1) * 64;
        const uint64_t sample_count = rows / 8 + 1;
        require(fm.size() == 48 + checkpoints + 5 * sample_count + 8,
                "compressed FM index has unexpected size");
        tiles = fm.data() + 48;
        sample_hi = tiles + checkpoints;
        sample_lo = sample_hi + sample_count;
        sentinel = get_bytes(sample_lo + 4 * sample_count, 8);
        require(sentinel && sentinel < rows, "invalid BWT sentinel");
        for (int i = 0; i < 5; ++i) first[i] = 1 + get_bytes(fm.data() + 8 * (i + 1), 8);
        require(first[0] == 1 && first[4] == rows && std::is_sorted(first, first + 5),
                "invalid BWT counts");
        text = indexed_text.data();
        require(sample(0) == rows - 1, "invalid empty suffix sample");
    }

    uint64_t sample(uint64_t row) const {
        return (uint64_t(sample_hi[row / 8]) << 32) | get_bytes(sample_lo + 4 * (row / 8), 4);
    }

    uint64_t prev_row(uint64_t row, uint64_t pos) const {
        require((row == sentinel) == (pos == 0), "invalid sentinel position");
        if (!pos) return 0;
        const uint8_t *tile = tiles + 64 * (row / 64);
        const unsigned a = text[pos - 1];
        const unsigned shift = 63 - unsigned(row % 64);
        require(a < 4, "invalid indexed base");
        const uint64_t bits = get_bytes(tile + 8 * (4 + a), 8);
        require(bits & (uint64_t(1) << shift), "BWT disagrees with indexed base");
        const uint64_t next = first[a] + get_bytes(tile + 8 * a, 8) +
                              __builtin_popcountll(bits & ((~uint64_t(1)) << shift));
        require(next < rows, "invalid LF transition");
        return next;
    }

    unsigned compare(uint64_t a, uint64_t b) const {
        const unsigned limit = std::min<uint64_t>(cap, rows - 1 - std::max(a, b));
        unsigned length = 0;
        while (length + 8 <= limit) {
            const uint64_t different = get_bytes(text + a + length, 8) ^ get_bytes(text + b + length, 8);
            if (different) return length + __builtin_ctzll(different) / 8;
            length += 8;
        }
        while (length < limit && text[a + length] == text[b + length]) ++length;
        return length;
    }

    // Size and CRC-32 of an input file, read while it keeps the identity it had when it was mapped. Also
    // fills the binding cache (src/index_binding.h).
    static IndexContent measure(const std::string &path, const struct stat &seen, unsigned workers) {
        index_binding::Content content{};
        require(index_binding::record(path.c_str(), index_binding::stamp(seen), int(workers), content),
                "cannot checksum an index file, or it changed during construction");
        return {content.bytes, content.crc, 0};
    }

    void check_unchanged() const {
        struct stat current{};
        IndexIdentity initial = IndexIdentity::from(fm_stat);
        require(!stat(fm_path.c_str(), &current), "FM index unavailable");
        auto now = IndexIdentity::from(current);
        require(!memcmp(&initial, &now, sizeof(now)), "FM index changed during construction");
        initial = IndexIdentity::from(text_stat);
        require(!stat(text_path.c_str(), &current), "indexed text unavailable");
        now = IndexIdentity::from(current);
        require(!memcmp(&initial, &now, sizeof(now)), "indexed text changed during construction");
    }
};

struct TempDirectory {
    fs::path path;
    explicit TempDirectory(const fs::path &base) {
        std::string pattern = (base / "repeat-prefix.XXXXXX").string();
        require(mkdtemp(pattern.data()) != nullptr, "cannot create scratch directory");
        path = pattern;
    }
    ~TempDirectory() {
        std::error_code error;
        fs::remove_all(path, error);
    }
};

class Publication {
    fs::path target_;
    std::string temporary_;
    File output_;
    bool published_ = false;

    static std::string temporary(const fs::path &target) {
        return (target.parent_path() / ".repeat-prefix.XXXXXX").string();
    }
public:
    explicit Publication(const fs::path &target)
        : target_(target), temporary_(temporary(target)), output_(mkstemp(temporary_.data())) {
        if (flock(output_.get(), LOCK_EX | LOCK_NB)) {
            unlink(temporary_.c_str());
            throw std::runtime_error("cannot lock staged sidecar");
        }
    }

    ~Publication() { if (!published_) unlink(temporary_.c_str()); }

    File &output() { return output_; }

    void publish() {
        require(!fchmod(output_.get(), 0444) && !fsync(output_.get()), "cannot seal and sync sidecar");
        if (const int error = publish_file::move_no_replace(temporary_.c_str(), target_.c_str()))
            throw std::runtime_error("cannot publish " + target_.string() + " without replacing an existing file (" +
                                     std::strerror(error) + ")");
        published_ = true;
        const auto directory = target_.has_parent_path() ? target_.parent_path() : fs::path(".");
        if (const int error = publish_file::sync_directory(directory.c_str()))
            throw std::runtime_error("cannot sync sidecar directory (" + std::string(std::strerror(error)) + ")");
    }
};

class Buckets {
    const fs::path &directory_;
    const char *label_;
    const unsigned bits_;
    std::vector<std::mutex> locks_;

public:
    const uint64_t bucket_size, count;

    Buckets(const fs::path &directory, const char *label, unsigned bits, uint64_t rows)
        : directory_(directory), label_(label), bits_(bits), locks_((rows + (uint64_t(1) << bits) - 1) >> bits),
          bucket_size(uint64_t(1) << bits), count(locks_.size()) {}

    fs::path path(uint64_t i) const { return directory_ / (std::string(label_) + std::to_string(i)); }

    template<size_t size> class Writer {
        using Record = std::array<uint8_t, size>;
        Buckets &b_;
        std::vector<std::vector<Record>> buffers_;

        void flush(uint64_t bucket) {
            auto &records = buffers_[bucket];
            if (records.empty()) return;
            std::lock_guard<std::mutex> lock(b_.locks_[bucket]);
            File out(open(b_.path(bucket).c_str(), O_WRONLY | O_CREAT | O_APPEND | O_CLOEXEC, 0600));
            out.write_all(records.data(), records.size() * size);
            records.clear();
        }

    public:
        static constexpr uint64_t buffer_bytes = 32768;
        explicit Writer(Buckets &b) : b_(b), buffers_(b.count) {}

        void add(uint64_t index, uint64_t value) {
            const uint64_t bucket = index >> b_.bits_;
            const uint64_t offset = index & (b_.bucket_size - 1);
            auto &records = buffers_[bucket];
            if (!records.capacity()) records.reserve(buffer_bytes / size);
            Record record;
            put_bytes(record.data(), offset, 3);
            put_bytes(record.data() + 3, value, size - 3);
            records.push_back(record);
            if (records.size() == buffer_bytes / size) flush(bucket);
        }

        void finish() { for (uint64_t i = 0; i < b_.count; ++i) flush(i); }
    };

    template<size_t size, class Consume> void read_bucket(uint64_t i, uint64_t expected, Consume consume) const {
        const fs::path file = path(i);
        File in(open(file.c_str(), O_RDONLY | O_CLOEXEC));
        struct stat stat{};
        require(!fstat(in.get(), &stat) && uint64_t(stat.st_size) == expected * size,
                "bucket has unexpected record count");
        std::array<uint8_t, 65536> buffer;
        while (expected) {
            const size_t records = std::min<uint64_t>(expected, buffer.size() / size);
            in.read_exact(buffer.data(), records * size);
            for (size_t j = 0; j < records; ++j) {
                const uint8_t *record = buffer.data() + j * size;
                consume(get_bytes(record, 3), get_bytes(record + 3, size - 3));
            }
            expected -= records;
        }
        require(!unlink(file.c_str()), "cannot remove consumed bucket");
    }
};

static void spool_rows(const Input &in, Buckets &rows, unsigned workers)
{
    std::atomic<bool> failed{false};
    std::mutex error_mutex;
    std::exception_ptr error;
    std::vector<std::thread> threads;
    auto build = [&](unsigned worker) {
        try {
            Buckets::Writer<8> out(rows);
            for (uint64_t start = 8 * worker; start < in.rows && !failed.load(std::memory_order_relaxed);
                 start += 8 * workers) {
                uint64_t row = start, pos = in.sample(start);
                require(pos < in.rows, "sample coordinate out of range");
                for (;;) {
                    out.add(row, pos);
                    row = in.prev_row(row, pos);
                    pos = pos ? pos - 1 : in.rows - 1;
                    if (row % 8 == 0) {
                        require(in.sample(row) == pos, "LF segment fails its next sample");
                        break;
                    }
                }
            }
            if (!failed.load(std::memory_order_relaxed)) out.finish();
        } catch (...) {
            std::lock_guard<std::mutex> lock(error_mutex);
            if (!error) error = std::current_exception();
            failed.store(true, std::memory_order_relaxed);
        }
    };
    try {
        for (unsigned i = 1; i < workers; ++i) threads.emplace_back(build, i);
        build(0);
    } catch (...) {
        failed.store(true, std::memory_order_relaxed);
        for (auto &thread : threads) thread.join();
        throw;
    }
    for (auto &thread : threads) thread.join();
    if (error) std::rethrow_exception(error);
}

static uint64_t spool_repeats(const Input &in, const Buckets &rows, Buckets &repeats)
{
    Buckets::Writer<4> out(repeats);
    uint64_t previous = in.rows, matched_bases = 0;
    unsigned previous_lcp = 0;
    std::vector<uint64_t> positions;
    for (uint64_t i = 0; i < rows.count; ++i) {
        const uint64_t count = std::min(rows.bucket_size, in.rows - i * rows.bucket_size);
        positions.assign(count, in.rows);
        rows.read_bucket<8>(i, count, [&](uint64_t offset, uint64_t pos) {
            require(offset < count && pos < in.rows && positions[offset] == in.rows,
                    "row bucket has invalid or duplicate coordinate");
            positions[offset] = pos;
        });
        for (const uint64_t pos : positions) {
            if (previous < in.rows) {
                const unsigned lcp = in.compare(previous, pos);
                out.add(previous, std::max(previous_lcp, lcp));
                previous_lcp = lcp;
                matched_bases += lcp;
            }
            previous = pos;
        }
    }
    out.add(previous, previous_lcp);
    out.finish();
    return matched_bases;
}

static Header encode(const Input &in, const Buckets &buckets, File &out, const IndexContent &source)
{
    Header h{};
    out.write_all(&h, sizeof(h));
    out.write_all(&source, sizeof(source));
    std::vector<uint8_t> directory;
    directory.reserve(samples(in.rows));
    std::vector<uint64_t> window;
    window.reserve(65536);
    uLong crc = 0;
    auto flush = [&]() {
        const size_t bytes = window.size() * sizeof(window[0]);
        out.write_all(window.data(), bytes);
        crc = crc32_z(crc, reinterpret_cast<const Bytef *>(window.data()), bytes);
        window.clear();
    };
    auto append = [&](uint64_t word) {
        window.push_back(word);
        if (window.size() == window.capacity()) flush();
    };

    uint64_t index = 0, word = 0;
    uint16_t previous = 0;
    std::vector<uint16_t> values;
    for (uint64_t i = 0; i < buckets.count; ++i) {
        const uint64_t start = i * buckets.bucket_size;
        const uint64_t count = std::min(buckets.bucket_size, in.rows - start);
        values.assign(count, cap + 1);
        buckets.read_bucket<4>(i, count, [&](uint64_t offset, uint64_t value) {
            require(offset < count && values[offset] > cap, "invalid or duplicate position");
            values[offset] = value;
        });

        for (uint64_t j = 0; j < count; ++j) {
            const uint64_t pos = start + j;
            const uint16_t value = values[j];
            require(value <= cap && pos + value < in.rows && previous <= value + 1,
                    "invalid repeated-prefix monotonicity");
            const uint64_t bit = 2 * pos + value;
            while (index < bit / 64) {
                append(word);
                word = 0;
                ++index;
            }
            word |= uint64_t(1) << (bit % 64);
            if (pos % step == 0) directory.push_back(value);
            previous = value;
        }
    }
    append(word);
    for (++index; index < words(in.rows); ++index) append(0);
    if (!window.empty()) flush();
    out.write_all(directory.data(), directory.size());

    memcpy(h.format, magic, sizeof(h.format));
    h.format_version = version;
    h.endian = 0x0807060504030201ULL;
    h.rows = in.rows;
    h.sentinel = in.sentinel;
    h.max_length = cap;
    h.sample_step = step;
    h.index = IndexIdentity::from(in.fm_stat);
    h.payload_crc = crc32_z(crc, directory.data(), directory.size());
    require(lseek(out.get(), 0, SEEK_SET) == 0, "cannot seek to sidecar header");
    out.write_all(&h, sizeof(h));
    out.write_all(&source, sizeof(source));
    return h;
}

// One complete LF walk from the empty suffix verifies every text coordinate.
static void publish_binding(const char *prefix, const char *target)
{
    Input in(prefix);
    const IndexContent bwt = Input::measure(in.fm_path, in.fm_stat, 8);
    const IndexContent text = Input::measure(in.text_path, in.text_stat, 8);
    uint64_t totals[4]{};
    for (uint64_t start = 0; start < in.rows; start += 64) {
        const auto *tile = in.tiles + start;
        const unsigned used = std::min<uint64_t>(64, in.rows - start);
        const uint64_t valid = UINT64_MAX << (64 - used);
        uint64_t seen = (start <= in.sentinel && in.sentinel - start < used)
            ? uint64_t(1) << (63 - (in.sentinel - start)) : 0;
        for (unsigned base = 0; base < 4; ++base) {
            const auto bits = get_bytes(tile + 8 * (4 + base), 8);
            require(!(bits & ~valid) && !(seen & bits), "invalid BWT symbol planes");
            require(get_bytes(tile + 8 * base, 8) == totals[base], "invalid BWT cumulative rank");
            seen |= bits;
            totals[base] += __builtin_popcountll(bits);
        }
        require(seen == valid, "missing BWT symbol");
    }
    for (unsigned base = 0; base < 4; ++base)
        require(totals[base] == in.first[base+1] - in.first[base], "incorrect BWT column totals");
    uint64_t row = 0;
    for (uint64_t position = in.rows; position-- > 0;) {
        if (row % 8 == 0)
            require(in.sample(row) == position, "LF walk disagrees with stored sample");
        row = in.prev_row(row, position);
    }
    require(row == 0, "LF walk failed to close");
    in.check_unchanged();
    const cross_witness::Manifest proof{
        cross_witness::binding_magic, cross_witness::binding_version, cross_witness::binding_endian,
        in.rows, in.sentinel, cross_witness::identity(in.fm_stat), cross_witness::identity(in.text_stat),
        bwt.crc, text.crc
    };
    Publication output(target);
    output.output().write_all(&proof, sizeof(proof));
    in.check_unchanged();
    output.publish();
    printf("verified_rows=%lu binding_bytes=%zu\n", in.rows, sizeof(proof));
}

int main(int argc, char **argv)
{
    if (argc == 4 && std::strcmp(argv[1], "--witness-binding") == 0) {
        try {
            publish_binding(argv[2], argv[3]);
            return 0;
        } catch (const std::exception &e) {
            fprintf(stderr, "%s\n", e.what());
            return 1;
        }
    }
    const bool write_receipt = argc == 9 && std::strcmp(argv[7], "--mmap-receipt") == 0;
    if (argc != 7 && !write_receipt) {
        fprintf(stderr, "usage: %s index-prefix output scratch-dir bucket-bits workers scratch-limit-bytes [--mmap-receipt path]\n"
                        "       %s --witness-binding index-prefix output\n", argv[0], argv[0]);
        return 2;
    }
    try {
        Input in(argv[1]);
        const auto bits = std::stoul(argv[4]);
        const auto workers = std::stoul(argv[5]);
        const auto limit = std::stoull(argv[6]);
        require(bits >= 10 && bits <= 24 && workers >= 1 && workers <= 32, "invalid bucket or worker count");

        const uint64_t bucket_count = (in.rows + (uint64_t(1) << bits) - 1) >> bits;
        const uint64_t writer_memory = bucket_count * workers * Buckets::Writer<8>::buffer_bytes;
        require(writer_memory <= uint64_t(4) << 30, "buffer budget too large");
        const uint64_t sidecar_bytes = header_bytes(version) + words(in.rows) * 8 + samples(in.rows);
        struct statvfs space{};
        require(!statvfs(argv[3], &space), "cannot check scratch capacity");
        const uint64_t scratch_peak = 8 * in.rows + sidecar_bytes + (2 * bucket_count + 1) * space.f_frsize;
        require(scratch_peak <= limit && scratch_peak <= uint64_t(space.f_bavail) * space.f_frsize,
                "scratch capacity too small");
        const fs::path target(argv[2]);
        const fs::path output_dir = target.has_parent_path() ? target.parent_path() : fs::path(".");
        require(!statvfs(output_dir.c_str(), &space) &&
                sidecar_bytes <= uint64_t(space.f_bavail) * space.f_frsize, "output capacity too small");
        require(!fs::exists(target), "output already exists");
        if (write_receipt) require(!fs::exists(argv[8]), "receipt already exists");

        const auto start = Clock::now();
        const IndexContent index = Input::measure(in.fm_path, in.fm_stat, workers);
        TempDirectory temp(argv[3]);
        Buckets rows(temp.path, "row.", bits, in.rows), repeats(temp.path, "position.", bits, in.rows);
        spool_rows(in, rows, workers);
        const auto spooled = Clock::now();
        const uint64_t lcp_sum = spool_repeats(in, rows, repeats);
        const auto compared = Clock::now();
        Publication output(target);
        const Header header = encode(in, repeats, output.output(), index);
        in.check_unchanged();
        output.publish();
        if (write_receipt) {
            struct stat annotation{};
            require(!fstat(output.output().get(), &annotation), "cannot identify published annotation");
            ReceiptV2 full{};
            Receipt &receipt = full.base;
            memcpy(receipt.magic, receipt_magic, sizeof(receipt.magic));
            receipt.version = receipt_version;
            receipt.endian = receipt_endian;
            receipt.rows = header.rows;
            receipt.sentinel = header.sentinel;
            receipt.payload_crc = header.payload_crc;
            receipt.index = header.index;
            receipt.annotation = IndexIdentity::from(annotation);
            full.index_content = index;
            Publication proof(argv[8]);
            proof.output().write_all(&full, sizeof(full));
            in.check_unchanged();
            proof.publish();
        }
        const auto finished = Clock::now();
        auto seconds = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };
        printf("rows=%lu buckets=%lu workers=%lu bytes=%lu scratch_bound=%lu writer_bound=%lu "
               "matched_neighbor_bases=%lu lf_spool_s=%.4f compare_spool_s=%.4f encode_publish_s=%.4f total_s=%.4f\n",
               in.rows, bucket_count, workers, sidecar_bytes, scratch_peak, writer_memory, lcp_sum,
               seconds(start, spooled), seconds(spooled, compared), seconds(compared, finished),
               seconds(start, finished));
    } catch (const std::exception &e) {
        fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
