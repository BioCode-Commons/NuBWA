// nubwa-fm-core INDEX_PREFIX OUTPUT [WORKERS]: build the shared FM core sidecar (src/fm_core.h) for a
// BWA-MEM2 index: the checkpoints of INDEX.bwt.2bit.64 and the packed reference INDEX.pac at 2 MiB-aligned
// offsets, bound to the identity, size and CRC-32 of both files. When INDEX.0123 equals the decoded INDEX.pac,
// the sidecar also records the identity and CRC-32 of INDEX.0123. OUTPUT must not exist; it is published
// read-only and complete.
#include "fm_core.h"
#include "pac_binding.h"
#include "publish_file.h"

#include <cinttypes>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

[[noreturn]] void fail(const std::string &message)
{
    std::fprintf(stderr, "nubwa-fm-core: %s\n", message.c_str());
    std::exit(1);
}

int open_source(const std::string &path, fm_core::Identity &identity)
{
    const int fd = open(path.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd < 0 || !fm_core::identify(fd, identity)) fail("cannot open " + path);
    return fd;
}

bool write_exact(int fd, const void *buffer, size_t bytes, uint64_t offset)
{
    auto *at = static_cast<const uint8_t *>(buffer);
    while (bytes) {
        const ssize_t n = pwrite(fd, at, bytes, off_t(offset));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return false;
        at += n;
        offset += uint64_t(n);
        bytes -= size_t(n);
    }
    return true;
}

// Copies [from, from + bytes) of source to [to, to + bytes) of target on `workers` threads in 64 MiB pieces
// and returns the CRC-32 of the copied bytes.
uint32_t copy_section(int source, uint64_t from, int target, uint64_t to, uint64_t bytes, unsigned workers)
{
    constexpr uint64_t piece = uint64_t(64) << 20;
    const uint64_t pieces = (bytes + piece - 1) / piece;
    std::vector<uint32_t> crc(pieces);
    std::atomic<uint64_t> next{0};
    std::atomic<bool> ok{true};
    auto work = [&] {
        std::vector<uint8_t> buffer(piece);
        for (uint64_t i; (i = next.fetch_add(1)) < pieces && ok;) {
            const uint64_t length = std::min(piece, bytes - i * piece);
            if (!fm_core::read_exact(source, buffer.data(), length, from + i * piece) ||
                !write_exact(target, buffer.data(), length, to + i * piece)) {
                ok = false;
                return;
            }
            crc[i] = fm_core::crc32_update(0, buffer.data(), length);
        }
    };
    std::vector<std::thread> pool;
    for (unsigned i = 1; i < workers; ++i) pool.emplace_back(work);
    work();
    for (auto &thread : pool) thread.join();
    if (!ok) fail("cannot copy a section");
    uint32_t total = 0;
    for (uint64_t i = 0; i < pieces; ++i)
        total = uint32_t(crc32_combine(total, crc[i], z_off_t(std::min(piece, bytes - i * piece))));
    return total;
}

} // namespace

int main(int argc, char **argv)
{
    if (argc < 3 || argc > 4) {
        std::fprintf(stderr, "Usage: nubwa-fm-core INDEX_PREFIX OUTPUT [WORKERS]\n");
        return 2;
    }
    const std::string prefix = argv[1], output = argv[2];
    const long requested = argc > 3 ? std::strtol(argv[3], nullptr, 10) : 8;
    if (requested < 1 || requested > 64) fail("WORKERS must be 1 to 64");
    const unsigned workers = unsigned(requested);
    const auto started = std::chrono::steady_clock::now();
    struct stat existing{};
    if (lstat(output.c_str(), &existing) == 0) fail(output + " already exists");

    fm_core::Header h{};
    h.magic = fm_core::magic;
    h.version = fm_core::version;
    h.bytes = sizeof(fm_core::Header);
    h.endian = fm_core::endian;
    const int bwt = open_source(prefix + ".bwt.2bit.64", h.bwt);
    const int pac = open_source(prefix + ".pac", h.pac);

    int64_t head[6];
    if (!fm_core::read_exact(bwt, head, sizeof(head), 0)) fail("truncated INDEX.bwt.2bit.64");
    h.rows = head[0];
    std::memcpy(h.counts, head + 1, sizeof(h.counts));
    uint8_t last = 0;
    if (h.pac[2] < 2 || !fm_core::read_exact(pac, &last, 1, h.pac[2] - 1)) fail("truncated INDEX.pac");
    h.l_pac = int64_t(h.pac[2] - 2) * 4 + last;   // as bwa's pac_seq_len: the last byte is l_pac % 4
    if (h.rows <= 1 || h.l_pac <= 0 || h.rows != 2 * h.l_pac + 1)
        fail("INDEX.bwt.2bit.64 and INDEX.pac do not describe the same reference");
    h.checkpoints = {fm_core::alignment, fm_core::checkpoint_section_bytes(h.rows), 0, 0};
    h.packed = {fm_core::align_up(h.checkpoints.offset + h.checkpoints.length),
                fm_core::packed_section_bytes(h.l_pac), 0, 0};
    if (h.bwt[2] < fm_core::bwt_header_bytes + h.checkpoints.length || h.pac[2] < h.packed.length)
        fail("index files are shorter than their checkpoints or packed reference");

    // INDEX.0123: compare it with the decoded packed reference once, here, instead of in every aligner.
    const std::string text_path = prefix + ".0123";
    const int text = open(text_path.c_str(), O_RDONLY | O_CLOEXEC);
    const char *text_result = "absent";
    if (text >= 0) {
        fm_core::Identity before{}, after{};
        std::vector<uint8_t> packed(h.packed.length);
        if (!fm_core::identify(text, before) || !fm_core::read_exact(pac, packed.data(), packed.size(), 0))
            fail("cannot read INDEX.pac or INDEX.0123");
        if (!pac_aln::available()) {
            text_result = "not compared (this host lacks AVX-512 VBMI)";
        } else if (pac_aln::matches_expanded(text, packed.data(), h.l_pac, int64_t(before[2]), int(workers)) &&
                   fm_core::identify(text, after) && after == before) {
            index_binding::Content text_content{};
            if (!index_binding::record(text, before, int(workers), text_content))
                fail("cannot checksum INDEX.0123, or it changed while the sidecar was built");
            h.flags |= fm_core::flag_text;
            h.text = before;
            h.text_crc = text_content.crc;
            text_result = "equal to the decoded INDEX.pac; bound";
        } else {
            text_result = "differs from the decoded INDEX.pac; not bound";
        }
        close(text);
    }

    std::string staged = output + ".XXXXXX";
    const int target = mkstemp(staged.data());
    if (target < 0) fail("cannot create a file next to " + output);
    const uint64_t total = h.packed.offset + h.packed.length;
    if (ftruncate(target, off_t(total))) fail("cannot size " + staged);
    h.checkpoints.crc = copy_section(bwt, fm_core::bwt_header_bytes, target, h.checkpoints.offset,
                                     h.checkpoints.length, workers);
    h.packed.crc = copy_section(pac, 0, target, h.packed.offset, h.packed.length, workers);
    // The size and CRC-32 of both files, so that a copy of the index binds by content (src/index_binding.h).
    index_binding::Content bwt_content{}, pac_content{};
    if (!index_binding::record(bwt, h.bwt, int(workers), bwt_content) ||
        !index_binding::record(pac, h.pac, int(workers), pac_content)) {
        unlink(staged.c_str());
        fail("cannot checksum the index, or it changed while the sidecar was built");
    }
    h.bwt_crc = bwt_content.crc;
    h.pac_crc = pac_content.crc;
    fm_core::Identity bwt_after{}, pac_after{};
    if (!fm_core::identify(bwt, bwt_after) || bwt_after != h.bwt || !fm_core::identify(pac, pac_after) ||
        pac_after != h.pac) {
        unlink(staged.c_str());
        fail("the index changed while the sidecar was built");
    }
    h.header_crc = fm_core::header_checksum(h);
    if (!write_exact(target, &h, sizeof(h), 0) || fsync(target) || fchmod(target, 0444) || close(target)) {
        unlink(staged.c_str());
        fail("cannot write " + staged);
    }
    // Publishes the complete file and never replaces an existing one.
    if (const int error = publish_file::move_no_replace(staged.c_str(), output.c_str())) {
        unlink(staged.c_str());
        fail("cannot publish " + output + " (" + std::strerror(error) + ")");
    }
    close(bwt);
    close(pac);
    std::printf("fm-core %s: rows=%" PRId64 " l_pac=%" PRId64 " cp_bytes=%" PRIu64 " pac_bytes=%" PRIu64
                " cp_crc=%08x pac_crc=%08x file_bytes=%" PRIu64 " INDEX.0123 %s; %.1f s\n", output.c_str(), h.rows,
                h.l_pac, h.checkpoints.length, h.packed.length, h.checkpoints.crc, h.packed.crc, total, text_result,
                std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count());
    return 0;
}
