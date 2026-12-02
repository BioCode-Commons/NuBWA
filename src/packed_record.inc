// Included in bwa.cpp alongside the original converter.
int bseq_read_one_packed(void *ks_, bseq1_t *s, int copy_comment, bool &packed,
                        bool force_fallback)
{
    auto *ks = static_cast<kseq_t *>(ks_);
    FastqView view;
    if (!force_fallback && ks->last_char == 0 &&
        fastq_view(ks->f->buf, ks->f->begin, ks->f->end, view)) {
        // The record is in the buffer: build it from there, what kseq_read, trim_readno and
        // the packing below produce from it. Nothing is consumed unless the allocation works.
        size_t name_size = view.name_size;
        if (name_size > 2 && view.name[name_size - 2] == '/' && unsigned(view.name[name_size - 1] - '0') < 10u)
            name_size -= 2;
        const size_t comment_size = copy_comment ? view.comment_size : 0;
        const size_t total = name_size + 1 + 2 * (view.seq_size + 1) + (comment_size ? comment_size + 1 : 0);
        char *storage = static_cast<char *>(malloc(total));
        if (storage) {
            s->name = storage;
            memcpy(storage, view.name, name_size);
            storage[name_size] = 0;
            storage += name_size + 1;
            s->seq = storage;
            memcpy(storage, view.seq, view.seq_size);
            storage[view.seq_size] = 0;
            storage += view.seq_size + 1;
            s->qual = storage;
            memcpy(storage, view.qual, view.seq_size);
            storage[view.seq_size] = 0;
            storage += view.seq_size + 1;
            if (comment_size) {
                s->comment = storage;
                memcpy(storage, view.comment, comment_size);
                storage[comment_size] = 0;
            } else {
                s->comment = nullptr;
            }
            s->l_seq = static_cast<int>(view.seq_size);
            ks->f->begin = view.next;
            packed = true;
            return 0;
        }
    }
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
        kseq2bseq1(ks, s, copy_comment);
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
