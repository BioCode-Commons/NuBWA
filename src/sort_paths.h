// Called only after mem_mark_primary_se assigns one hash to each ordinal.
static bool mem_sort_primary_identity(int n, const mem_alnreg_t *a)
{
    for (int i = 1; i < n; ++i)
        if (alnreg_hlt(a[i], a[i - 1])) return false;
    return true;
}

static inline void mem_sort_primary_two(mem_alnreg_t *a)
{
    if (alnreg_hlt(a[1], a[0])) std::swap(a[0], a[1]);
}

static bool mem_sort_primary_runs(int n, mem_alnreg_t *a)
{
    if (n <= 1) return true;
    if (n == 2) {
        mem_sort_primary_two(a);
        return true;
    }

    // Check every score before moving any region. The first tie inversion
    // identifies the earliest score run that requires sorting.
    int first = n;
    for (int i = 1; i < n; ++i) {
        if (a[i].score > a[i - 1].score) return false;
        if (first == n && a[i].score == a[i - 1].score && alnreg_hlt(a[i], a[i - 1]))
            first = i - 1;
    }
    if (first == n) return true;
    while (first > 0 && a[first - 1].score == a[first].score) --first;

    // Distinct ordinal hashes make score/is_alt/hash a strict total order.
    // The full sort cannot move a region outside its equal-score run.
    for (int start = first; start < n;) {
        int end = start + 1;
        while (end < n && a[end].score == a[start].score) ++end;
        if (end - start == 2)
            mem_sort_primary_two(a + start);
        else if (end - start > 2)
            mem_sort_ars_hash(end - start, a + start, 0);
        start = end;
    }
    return true;
}
