#!/usr/bin/env python3
"""Compare two BWAOPT_SMEM_DUMP files.

Each line: name pass m n k l s, in the order the kernels produced them.
For every (read name, pass) the script compares
  * the exact sequence of SMEMs (order-sensitive hash), and
  * the multiset of SMEMs (order-insensitive hash + count).
Works for dumps from any thread count (blocks may be interleaved
differently between runs, but the per-read sequence is deterministic).
Exit 0 if both comparisons agree for every key, 1 otherwise.
"""
import hashlib
import sys


def h64(b):
    return int.from_bytes(hashlib.blake2b(b, digest_size=8).digest(), "little")


def load(path):
    d = {}
    M = (1 << 64) - 1
    with open(path, "rb") as f:
        for line in f:
            name, p, rest = line.rstrip(b"\n").split(b"\t", 2)
            key = name + b"\t" + p
            lh = h64(rest)
            e = d.get(key)
            if e is None:
                d[key] = [lh, lh, 1]
            else:
                e[0] = h64(e[0].to_bytes(8, "little") + rest)  # sequence hash
                e[1] = (e[1] + lh) & M                          # multiset hash
                e[2] += 1
    return d


def main():
    a, b = load(sys.argv[1]), load(sys.argv[2])
    keys = set(a) | set(b)
    seq_diff = mset_diff = 0
    examples = []
    per_pass = {}
    for k in keys:
        ea, eb = a.get(k), b.get(k)
        p = k.split(b"\t")[1].decode()
        per_pass.setdefault(p, [0, 0])
        per_pass[p][0] += ea[2] if ea else 0
        per_pass[p][1] += eb[2] if eb else 0
        if ea is None or eb is None or ea[1] != eb[1] or ea[2] != eb[2]:
            mset_diff += 1
            seq_diff += 1
            if len(examples) < 10:
                examples.append(k.decode())
        elif ea[0] != eb[0]:
            seq_diff += 1
            if len(examples) < 10:
                examples.append(k.decode() + " (order only)")
    print("keys(read,pass): %d  smems per pass A/B: %s" % (
        len(keys), {p: tuple(v) for p, v in sorted(per_pass.items())}))
    print("multiset mismatches: %d  sequence mismatches: %d" % (mset_diff, seq_diff))
    for e in examples:
        print("  e.g.", e)
    sys.exit(0 if seq_diff == 0 and mset_diff == 0 else 1)


if __name__ == "__main__":
    main()
