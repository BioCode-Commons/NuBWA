// Included in the private bwa.cpp overlay beside the original converter.
int bseq_read_one_packed(void *ks_, bseq1_t *s, int copy_comment, bool &packed,
                        bool force_fallback)
{
    auto *ks = static_cast<kseq_t *>(ks_);
    const int64_t rc = kseq_read(ks);
    if (rc < 0) return static_cast<int>(rc);
    trim_readno(&ks->name);

    const char *fields[] = {ks->name.s, ks->seq.s, ks->qual.l ? ks->qual.s : nullptr,
                            copy_comment && ks->comment.l ? ks->comment.s : nullptr};
    size_t sizes[4] = {};
    size_t total = 0;
    bool representable = true;
    for (unsigned i = 0; i < 4; ++i) {
        if (!fields[i]) continue;
        // kseq lengths determine field presence. strdup copies the C-string prefix.
        const size_t length = strlen(fields[i]);
        // SAM formatting can index quality through the published sequence length.
        // Keep short quality strings in the original independent allocations.
        const bool short_quality = i == 2 && length < sizes[1] - 1;
        if (length >= SIZE_MAX - total || (i == 1 && length > INT_MAX) || short_quality) {
            representable = false;
            break;
        }
        sizes[i] = length + 1;
        total += sizes[i];
    }
    char *storage = representable && !force_fallback ? static_cast<char *>(malloc(total)) : nullptr;
    if (!storage) {
        // The original string allocations consume this same parsed, trimmed record.
        kseq2bseq1(ks, s);
        if (!copy_comment) { free(s->comment); s->comment = nullptr; }
        packed = false;
        return 0;
    }

    char **dest[] = {&s->name, &s->seq, &s->qual, &s->comment};
    for (unsigned i = 0; i < 4; ++i) {
        *dest[i] = sizes[i] ? storage : nullptr;
        if (sizes[i]) {
            memcpy(storage, fields[i], sizes[i]);
            storage += sizes[i];
        }
    }
    s->l_seq = static_cast<int>(sizes[1] - 1);
    packed = true;
    return 0;
}
