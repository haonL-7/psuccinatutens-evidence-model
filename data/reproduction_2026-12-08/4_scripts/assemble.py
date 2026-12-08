#!/usr/bin/env python3
"""assemble.py -- rebuild of the assembly-statistics / interval-extraction script
referenced by Supplementary_Methods_BLAST.md. NOT the original (not found on disk).

Two modes:
  stats  : report n_sequences, total_bp, N50, longest, GC, N-count per FASTA
  slice  : extract intervals from genome FASTAs into a two-sequence FASTA pair

Usage:
  assemble.py stats  <fasta...>
  assemble.py slice  <genome.fa> <seq_id> <start> <end> <strand:+|-> <out.fa>
"""
import sys


def read_fasta(path):
    seqs = {}
    order = []
    name = None
    buf = []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name = line[1:].split()[0]
            order.append(name)
            buf = []
        else:
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return order, seqs


def revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def stats(path):
    order, seqs = read_fasta(path)
    lens = sorted((len(seqs[n]) for n in order), reverse=True)
    total = sum(lens)
    acc = 0
    n50 = 0
    for L in lens:
        acc += L
        if acc >= total / 2:
            n50 = L
            break
    gc = sum(seqs[n].upper().count("G") + seqs[n].upper().count("C") for n in order)
    nn = sum(seqs[n].upper().count("N") for n in order)
    print("file\t%s" % path)
    print("n_sequences\t%d" % len(order))
    print("total_bp\t%d" % total)
    print("longest_bp\t%d" % lens[0])
    print("n50_bp\t%d" % n50)
    print("gc_pct\t%.2f" % (gc / total * 100))
    print("n_bases\t%d" % nn)


def main():
    mode = sys.argv[1]
    if mode == "stats":
        for p in sys.argv[2:]:
            stats(p)
    elif mode == "slice":
        genome, sid, start, end, strand, out = sys.argv[2:8]
        order, seqs = read_fasta(genome)
        s = seqs[sid][int(start) - 1:int(end)]
        if strand == "-":
            s = revcomp(s)
        open(out, "w").write(">%s:%s-%s(%s)\n%s\n" % (sid, start, end, strand, s))
        print("%s\t%d bp" % (out, len(s)))
    else:
        sys.exit("mode must be stats or slice")


if __name__ == "__main__":
    main()
