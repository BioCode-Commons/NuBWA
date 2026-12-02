/* Allocation-free re-implementation of klib's ks_introsort (ksort.h).
 *
 * ks_introsort is not stable, so callers that depend on the exact permutation
 * produced for equal keys must use the same algorithm.  The functions below
 * pass the same ordered value pairs to the comparators and produce the same
 * permutation as the corresponding algorithm in ksort.h. The partition
 * stack lives on the C stack. Insertion holds one element and shifts its
 * predecessors one position at a time. A comparator must read only the
 * values of its arguments, so it also works on small proxy records that
 * contain the compared fields and the original index.
 */
#ifndef KSORT_EXACT_H
#define KSORT_EXACT_H

#include <stddef.h>

namespace ksx {

#ifdef KSX_TEST_HOOKS
extern long combsort_calls; // test/rescue: proves the depth-limit fallback is exercised
#endif

template <class T, class LT>
static inline void insertsort(T *s, T *t, LT lt)
{
    T value;
    for (T *i = s + 1; i < t; ++i) {
        if (!lt(*i, *(i - 1))) continue;
        value = *i;
        T *j = i;
        do {
            *j = *(j - 1);
            --j;
        } while (j > s && lt(value, *(j - 1)));
        *j = value;
    }
}

template <class T, class LT>
static void combsort(size_t n, T a[], LT lt)
{
    const double shrink_factor = 1.2473309501039786540366528676643;
    int do_swap;
    size_t gap = n;
    T tmp, *i, *j;
#ifdef KSX_TEST_HOOKS
    ++combsort_calls;
#endif
    do {
        if (gap > 2) {
            gap = (size_t)(gap / shrink_factor);
            if (gap == 9 || gap == 10) gap = 11;
        }
        do_swap = 0;
        for (i = a; i < a + n - gap; ++i) {
            j = i + gap;
            if (lt(*j, *i)) {
                tmp = *i; *i = *j; *j = tmp;
                do_swap = 1;
            }
        }
    } while (do_swap || gap > 2);
    if (gap != 1) insertsort(a, a + n, lt);
}

template <class T, class LT>
static void introsort(size_t n, T a[], LT lt)
{
    struct stk_t { T *left, *right; long depth; };
    int d;
    T rp, swap_tmp;
    T *s, *t, *i, *j, *k;

    if (n < 1) return;
    else if (n == 2) {
        if (lt(a[1], a[0])) { swap_tmp = a[0]; a[0] = a[1]; a[1] = swap_tmp; }
        return;
    }
    for (d = 2; 1ul<<d < n; ++d);
    // klib allocates sizeof(size_t)*d+2 entries; at most d<=64 for any size_t n.
    stk_t stack[sizeof(size_t) * 64 + 2];
    stk_t *top = stack;
    s = a; t = a + (n-1); d <<= 1;
    while (1) {
        if (s < t) {
            if (--d == 0) {
                combsort(t - s + 1, s, lt);
                t = s;
                continue;
            }
            i = s; j = t; k = i + ((j-i)>>1) + 1;
            if (lt(*k, *i)) {
                if (lt(*k, *j)) k = j;
            } else k = lt(*j, *i)? i : j;
            rp = *k;
            if (k != t) { swap_tmp = *k; *k = *t; *t = swap_tmp; }
            for (;;) {
                do ++i; while (lt(*i, rp));
                do --j; while (i <= j && lt(rp, *j));
                if (j <= i) break;
                swap_tmp = *i; *i = *j; *j = swap_tmp;
            }
            swap_tmp = *i; *i = *t; *t = swap_tmp;
            if (i-s > t-i) {
                if (i-s > 16) { top->left = s; top->right = i-1; top->depth = d; ++top; }
                s = t-i > 16? i+1 : t;
            } else {
                if (t-i > 16) { top->left = i+1; top->right = t; top->depth = d; ++top; }
                t = i-s > 16? i-1 : s;
            }
        } else {
            if (top == stack) {
                insertsort(a, a+n, lt);
                return;
            } else { --top; s = top->left; t = top->right; d = (int)top->depth; }
        }
    }
}

} // namespace ksx

#endif
