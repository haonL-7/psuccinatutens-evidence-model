#!/usr/bin/env python3
"""Compute per-genome aligned-base coverage from a PAF file.

Coverage is the union of aligned target/query intervals (overlaps merged),
divided by the full genome length. Blank/duplicate hits are not double counted.
"""
import sys


def read_paf(path):
    rows = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        rows.append(f)
    return rows


def union_coverage(rows, side):
    """side='q' uses query fields (0,1,2,3); side='t' uses target fields (5,6,7,8)."""
    if side == "q":
        n_i, l_i, s_i, e_i = 0, 1, 2, 3
    else:
        n_i, l_i, s_i, e_i = 5, 6, 7, 8
    per = {}
    for f in rows:
        per.setdefault(f[n_i], (int(f[l_i]), []))[1].append((int(f[s_i]), int(f[e_i])))
    covered = 0
    for name, (length, ivs) in per.items():
        ivs.sort()
        merged = []
        for a, b in ivs:
            if merged and a <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        covered += sum(b - a for a, b in merged)
    return covered, per


def main():
    paf = sys.argv[1]
    rows = read_paf(paf)
    print("file\t%s" % paf)
    print("paf_records\t%d" % len(rows))
    for side, label in (("q", "query"), ("t", "target")):
        cov, per = union_coverage(rows, side)
        total = sum(L for L, _ in per.values())
        print("%s_sequences\t%d" % (label, len(per)))
        print("%s_sequence_total_bp\t%d" % (label, total))
        print("%s_covered_bp\t%d" % (label, cov))
        print("%s_coverage_pct_of_sequences_present\t%.2f" % (label, cov / total * 100))


if __name__ == "__main__":
    main()
