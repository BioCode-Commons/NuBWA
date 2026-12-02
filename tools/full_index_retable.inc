namespace paired_fm {
namespace {

class FileDescriptor {
public:
    explicit FileDescriptor(int descriptor) : value(descriptor)
    {
        require(value >= 0, "cannot open preprocessing input");
    }

    ~FileDescriptor() { if (value >= 0) close(value); }
    FileDescriptor(const FileDescriptor &) = delete;
    FileDescriptor &operator=(const FileDescriptor &) = delete;

    struct stat status() const
    {
        struct stat value_info{};
        require(fstat(value, &value_info) == 0 && S_ISREG(value_info.st_mode),
                "preprocessing input must be a regular file");
        return value_info;
    }

    void checked_close()
    {
        const int descriptor = value;
        value = -1;
        require(close(descriptor) == 0, "cannot close staged tail");
    }

    int value;
};

uint64_t time_nanos(const timespec &stamp)
{
    return uint64_t(stamp.tv_sec) * 1000000000 + stamp.tv_nsec;
}

bool same_input(const struct stat &a, const struct stat &b)
{
    return a.st_dev == b.st_dev && a.st_ino == b.st_ino && a.st_size == b.st_size &&
           time_nanos(a.st_mtim) == time_nanos(b.st_mtim) && time_nanos(a.st_ctim) == time_nanos(b.st_ctim);
}

void positioned_read(int descriptor, void *destination, size_t size, off_t offset)
{
    auto *target = static_cast<uint8_t *>(destination);
    size_t read_bytes = 0;
    while (read_bytes < size) {
        const ssize_t n = pread(descriptor, target + read_bytes, size - read_bytes, offset + read_bytes);
        if (n < 0 && errno == EINTR) continue;
        require(n > 0, "incomplete preprocessing input");
        read_bytes += size_t(n);
    }
}

} // namespace

void FullIndex::write_prepared_seed_tail(unsigned new_k, const std::string &prefix, int original_fd,
                                         const std::string &output)
{
    require(new_k > 10 && new_k <= 14 && seed_k_ == 10 && has_internal_seed_table() &&
            internal_seed_table_.empty(), "a checked shared-K10 v2 index is required");
    DiskHeader original{};
    positioned_read(original_fd, &original, sizeof(original), 0);
    require(original.magic == disk_magic && original.version == disk_version &&
            original.endian == disk_endian && original.bytes == sizeof(original) &&
            original.seed_k == 10 && original.rows == rows_ && original.sentinel == sentinel_ &&
            original.header_crc == checksum(&original, offsetof(DiskHeader, header_crc)) &&
            original.sections[3].length == seed_table_bytes() && original.sections[4].length == 0,
            "invalid original v2 shared-K10 header");
    require(reference_stamps(prefix) == original.stamps, "reference stamps changed before retabling");
    const ReferenceFingerprint source = fingerprint_reference(prefix);
    require(source.sizes == original.source_sizes && source.checksums == original.source_checksums &&
            reference_stamps(prefix) == original.stamps, "reference source bytes differ from the original image");

    // These are the actual published algorithms, running on the ranks just
    // loaded and verified by FullIndex::read_sidecar.
    build_seed_table(10, internal_seed_table_);
    require(internal_seed_table_.size() == seed_table_.size() &&
            std::memcmp(internal_seed_table_.data(), seed_table_.data(), seed_table_bytes()) == 0,
            "regenerated internal K10 differs from the original shared table");
    seed_k_ = new_k;
    build_seed_table(new_k, seed_table_);
    bind_internal_seed_table();

    DiskHeader prepared;
    std::memcpy(&prepared, &original, sizeof(prepared));
    prepared.seed_k = new_k;
    require(original.sections[3].offset == align_section(original.sections[2].offset + original.sections[2].length),
            "original table is not at the unchanged payload boundary");
    prepared.sections[3] = {original.sections[3].offset, seed_table_bytes(),
                            checksum(seed_table_.data(), seed_table_bytes()), 0};
    const uint64_t internal_start = align_section(prepared.sections[3].offset + prepared.sections[3].length);
    prepared.sections[4] = {internal_start, internal_seed_table_bytes(),
                            checksum(internal_seed_table_.data(), internal_seed_table_bytes()), 0};
    require(prepared.sections[4].crc == original.sections[3].crc, "original and internal K10 CRC differ");
    prepared.header_crc = checksum(&prepared, offsetof(DiskHeader, header_crc));
    const std::array<uint32_t, 5> crc = {
        prepared.sections[0].crc, prepared.sections[1].crc, prepared.sections[2].crc,
        prepared.sections[3].crc, prepared.sections[4].crc};
    validate(&crc);
    require(reference_stamps(prefix) == original.stamps, "reference stamps changed during retabling");

    const int raw_output = open(output.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC | O_NOFOLLOW, 0600);
    require(raw_output >= 0, "cannot create a fresh staged tail");
    FileDescriptor descriptor(raw_output);
    try {
        // The on-disk staging envelope is header followed by the tail at its
        // eventual selected-section offset. The unchanged prefix is excluded.
        write_exact(descriptor.value, &prepared, sizeof(prepared));
        write_exact(descriptor.value, seed_table_.data(), seed_table_bytes());
        const std::array<uint8_t, disk_alignment> zero{};
        write_exact(descriptor.value, zero.data(), internal_start - (original.sections[3].offset + seed_table_bytes()));
        write_exact(descriptor.value, internal_seed_table_.data(), internal_seed_table_bytes());
        require(fsync(descriptor.value) == 0, "cannot flush the staged tail");
        descriptor.checked_close();
    } catch (...) {
        unlink(output.c_str());
        throw;
    }
}

int prepare_seed_tail(const std::string &prefix, const std::string &input, unsigned k, const std::string &output)
{
    FileDescriptor original(open(input.c_str(), O_RDONLY | O_CLOEXEC | O_NOFOLLOW));
    const auto before = original.status();
    const auto stamps = reference_stamps(prefix);
    FileDescriptor legacy(open((prefix + CP_FILENAME_SUFFIX).c_str(), O_RDONLY | O_CLOEXEC));
    const auto legacy_before = legacy.status();
    require(legacy_before.st_size >= 16 && reference_file_stamp(legacy.value) == stamps[0],
            "pinned legacy index changed");
    Row rows = 0, sentinel = 0;
    positioned_read(legacy.value, &rows, sizeof(rows), 0);
    positioned_read(legacy.value, &sentinel, sizeof(sentinel), legacy_before.st_size - sizeof(sentinel));
    require(rows && sentinel < rows, "invalid pinned legacy index sentinel");

    const auto bound_path = std::string("/proc/self/fd/") + std::to_string(original.value);
    auto image = FullIndex::read_sidecar(bound_path, stamps, rows, sentinel);
    require(same_input(before, original.status()), "original index changed during checked loading");
    image.write_prepared_seed_tail(k, prefix, original.value, output);
    require(same_input(before, original.status()) && same_input(legacy_before, legacy.status()) &&
            reference_stamps(prefix) == stamps, "original index or reference changed during retabling");
    std::fprintf(stderr, "[full-index-retable] rows=%llu selected_k=%u selected_bytes=%zu internal_k10_bytes=%zu\n",
                 static_cast<unsigned long long>(rows), k, image.seed_table_bytes(), image.internal_seed_table_bytes());
    return 0;
}

} // namespace paired_fm

int main(int argc, char **argv)
{
    if (argc != 5 || (std::strcmp(argv[3], "11") && std::strcmp(argv[3], "12") &&
                      std::strcmp(argv[3], "13") && std::strcmp(argv[3], "14"))) {
        std::fprintf(stderr, "usage: retable REFERENCE_PREFIX K10_INDEX NEW_K STAGED_TAIL\n");
        return 2;
    }
    try {
        return paired_fm::prepare_seed_tail(argv[1], argv[2], 10u + (argv[3][1] - '0'), argv[4]);
    } catch (const std::exception &error) {
        std::fprintf(stderr, "full-index retable: %s\n", error.what());
        return 1;
    }
}
