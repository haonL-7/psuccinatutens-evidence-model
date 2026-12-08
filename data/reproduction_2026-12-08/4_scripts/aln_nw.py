#!/usr/bin/env python3
"""Global Needleman-Wunsch alignment of two sequences with parasail.

Params fixed per manuscript: nuc44, gap_open=10, gap_extend=1.
Slices are taken from the genome FASTAs directly so the intervals are reproducible.
"""
import sys
import parasail


def read_fasta(path):
    seqs = {}
    name = None
    buf = []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def stats(a, b):
    st = parasail.nw_stats_striped_16(a, b, 10, 1, parasail.nuc44)
    tr = parasail.nw_trace_striped_16(a, b, 10, 1, parasail.nuc44).get_traceback()
    A, B = tr.ref, tr.query
    cols = len(A)
    gap_cols = sum(1 for x, z in zip(A, B) if x == "-" or z == "-")
    mism = sum(1 for x, z in zip(A, B) if x != "-" and z != "-" and x != z)
    gap_open = 0
    prev = False
    for x, z in zip(A, B):
        g = (x == "-" or z == "-")
        if g and not prev:
            gap_open += 1
        prev = g
    return dict(
        score=st.score,
        reports_length=st.length,
        aln_columns=cols,
        matches=st.matches,
        mismatches=mism,
        gap_events=gap_open,
        gap_columns=gap_cols,
        gap_total_bp=gap_cols,
        identity_pct=st.matches / cols * 100,
    ), A, B


def main():
    ps_fa, yit_fa, out_prefix = sys.argv[1], sys.argv[2], sys.argv[3]
    ps_s, ps_e = 1930965, 1934950          # Chromosome1, 1-based inclusive
    yit_scaf, yit_s, yit_e = "NZ_GL830888.1", 64173, 68158

    ps = read_fasta(ps_fa)["Chromosome1"].upper()
    yit = read_fasta(yit_fa)[yit_scaf].upper()

    ps_iv = ps[ps_s - 1:ps_e]
    yit_iv = yit[yit_s - 1:yit_e]
    ps_rc = revcomp(ps_iv)

    open(out_prefix + "_PS_interval.fa", "w").write(
        ">PS_scpBC_interval_%d-%d_revcomp\n%s\n" % (ps_s, ps_e, ps_rc))
    open(out_prefix + "_YIT_interval.fa", "w").write(
        ">YIT_scpBC_interval_%s_%d-%d\n%s\n" % (yit_scaf, yit_s, yit_e, yit_iv))

    runs = [
        ("A_PS_revcomp_vs_YIT_forward", ps_rc, yit_iv),
        ("B_both_forward", ps_iv, yit_iv),
        ("C_YIT_revcomp_vs_PS_forward", ps_iv, revcomp(yit_iv)),
    ]
    lines = ["# parasail %s global NW, nuc44, gap_open=10 gap_extend=1" % parasail.__version__]
    for label, a, b in runs:
        s, A, B = stats(a, b)
        lines.append("[%s] %s" % (label, " ".join("%s=%s" % (k, round(v, 3) if isinstance(v, float) else v)
                                                  for k, v in s.items())))
        if label.startswith("A_"):
            with open(out_prefix + "_alignment.txt", "w") as fh:
                fh.write("\n".join(lines[:1]) + "\n")
                fh.write("# %s\n" % label)
                fh.write("# PS Chromosome1:%d-%d reverse-complemented\n" % (ps_s, ps_e))
                fh.write("# YIT %s:%d-%d forward\n" % (yit_scaf, yit_s, yit_e))
                fh.write("# score=%d identity=%.3f%% columns=%d matches=%d mismatches=%d gap_events=%d gap_columns=%d\n\n"
                         % (s["score"], s["identity_pct"], s["aln_columns"], s["matches"],
                            s["mismatches"], s["gap_events"], s["gap_columns"]))
                width = 60
                for i in range(0, len(A), width):
                    fh.write("PS_rc  %s\n" % A[i:i + width])
                    fh.write("       %s\n" % "".join("|" if x == z and x != "-" else " " for x, z in zip(A[i:i + width], B[i:i + width])))
                    fh.write("YIT    %s\n\n" % B[i:i + width])
    open(out_prefix + "_parasail_stats.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
