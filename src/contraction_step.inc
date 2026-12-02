#if SMEM_HAVE_CONTRACTION
    auto contract_recovered = [&](SmemSlot &t) SMEM_INLINE -> bool {
        if (int(t.smem.n) < t.x) return true;
        return contract_left(t);
    };
    auto contract_right = [&](SmemSlot &t) SMEM_INLINE -> bool {
        if (int(t.smem.n) == contraction[t.sid].right_limit) return contract_recovered(t);
        return contract_rank(t, PH_CONTRACT_RIGHT, t.smem.l);
    };
    auto contract_one_base = [&](SmemSlot &t, int start) SMEM_INLINE -> bool {
        const int base = enc_qdb[t.offset + start];
        t.smem = {uint32_t(t.rid), uint32_t(start), uint32_t(start),
                  count[base], count[3 - base], count[base + 1] - count[base]};
        return t.smem.s < t.minIntv || contract_right(t);
    };
    auto contract_step = [&](SmemSlot &t) SMEM_INLINE -> bool {
        auto &job = contraction[t.sid];
        const uint8_t *q = enc_qdb + t.offset;
        if (t.phase == PH_CONTRACT_LEFT) {
            SMEM child;
            const int start = t.j;
            BWD_EXT_INLINE(child, t.smem, q[start]);
            if (child.s >= t.minIntv) {
                child.m = start;
                t.smem = child;
                return contract_left(t);
            }

            contract_emit(t);
            if (int(t.smem.n) == t.x) {
                return true;
            }
            job.right_limit = int(t.smem.n) - 1;
            uint32_t word;
            if (job.right_limit - start + 1 >= short_word && pass3_code<short_word>(q + start, word)) {
                t.phase = PH_CONTRACT_WORD;
                t.smem.m = start;
                t.j = word;
                _mm_prefetch(reinterpret_cast<const char *>(pass3_table + word), _MM_HINT_T0);
                return false;
            }
            return contract_one_base(t, start);
        }
        if (t.phase == PH_CONTRACT_WORD) {
            const int start = t.smem.m;
            const SMEM word = shortInterval(t.j, t.rid, start);
            if (word.s >= t.minIntv) {
                t.smem = word;
                return contract_right(t);
            }
            if (int(word.n) <= t.x) return true;
            return contract_one_base(t, start);
        }

        const int end = t.smem.n + 1;
        SMEM reverse = t.smem;
        std::swap(reverse.k, reverse.l);
        SMEM child = fwdExtend(reverse, 3 - q[end]);
        if (child.s < t.minIntv) return contract_recovered(t);
        std::swap(child.k, child.l);
        child.n = end;
        t.smem = child;
        return contract_right(t);
    };
#endif
