#if SMEM_HAVE_CONTRACTION
    struct ContractionJob {
        SMEM forward;
        uint64_t remaining;
        int right_limit;
        int forward_phase;
    };
    enum { PH_CONTRACT_LEFT = 15, PH_CONTRACT_WORD, PH_CONTRACT_RIGHT };
    ContractionJob contraction[use_contraction ? SMEM_BATCH_K_DEFAULT : 1];

    auto contract_emit = [&](SmemSlot &t) SMEM_INLINE {
        if (t.smem.n - t.smem.m + 1 >= minSeedLen) t.out->push_back(t.smem);
    };
    auto contract_rank = [&](SmemSlot &t, int phase, int64_t begin) SMEM_INLINE -> bool {
        auto &job = contraction[t.sid];
        if (job.remaining == 0) {
            t.out->resize(t.roundStart);
            t.smem = job.forward;
            t.phase = job.forward_phase;
            // No candidate step changes x, nextX, numPrev or prev. Enter the
            // original initializer directly so this round cannot readmit.
            return nativeEndFwd(t);
        }
        --job.remaining;
        t.phase = phase;
        PF_LINE(cp, begin);
        PF_LINE(cp, begin + t.smem.s);
        return false;
    };
    auto contract_left = [&](SmemSlot &t) SMEM_INLINE -> bool {
        t.j = int(t.smem.m) - 1;
        if (t.j < 0 || enc_qdb[t.offset + t.j] >= 4) {
            contract_emit(t);
            return true;
        }
        return contract_rank(t, PH_CONTRACT_LEFT, t.smem.k);
    };
    auto endFwd = [&](SmemSlot &t) SMEM_INLINE -> bool {
        if constexpr (use_contraction) {
            if (K == SMEM_BATCH_K_DEFAULT && t.x > 0 && t.phase == PH_FWD_SHORT && t.smem.s >= t.minIntv) {
                auto &job = contraction[t.sid];
                job.forward = t.smem;
                job.forward_phase = t.phase;
                job.remaining = 8 * (uint64_t(t.len) + 1);
                return contract_left(t);
            }
        }
        return nativeEndFwd(t);
    };
#else
    auto &endFwd = nativeEndFwd;
#endif
