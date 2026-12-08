#!/usr/bin/env python3
"""rbh.py -- rebuild of the reciprocal-best-hit script referenced by
Supplementary_Methods_BLAST.md. NOT the original (not found on disk).

Reads two BLAST tabular outputs (A-vs-B and B-vs-A, outfmt 6 with
qseqid sseqid pident length ... bitscore) and reports pairs that are each
other's best hit by bitscore (ties broken by pident, then length).

Usage: rbh.py fwd.tsv rev.tsv > rbh.tsv
"""
import sys


def best_hits(path, qcol=0, scol=1, bcol=-1, pcol=2, lcol=3):
    best = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 4:
            continue
        q, s = f[qcol], f[scol]
        try:
            key = (float(f[bcol]), float(f[pcol]), int(f[lcol]))
        except ValueError:
            continue
        if q not in best or key > best[q][0]:
            best[q] = (key, s, f)
    return best


def main():
    fwd = best_hits(sys.argv[1])
    rev = best_hits(sys.argv[2])
    print("query\tsubject\tpident\tlength\tevalue")
    n = 0
    for q, (key, s, f) in fwd.items():
        if s in rev and rev[s][1] == q:
            print("%s\t%s\t%s\t%s\t%s" % (q, s, f[2], f[3], f[10] if len(f) > 10 else "NA"))
            n += 1
    sys.stderr.write("reciprocal best hits: %d\n" % n)


if __name__ == "__main__":
    main()
