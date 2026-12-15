import gzip
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner, substitution_matrices
import os
# Data root: set SW_DATA to the directory that holds tables2/ and fsdb_figshare/.
T = os.environ.get("SW_DATA", ".")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def load_faa(path, accs):
    out = {}
    with gzip.open(path, "rt") as fh:
        for rec in SeqIO.parse(fh, "fasta"):
            a = rec.id.split("|")[1] if "|" in rec.id else rec.id
            if a in accs: out[a] = str(rec.seq)
    return out
Q = {'scpA':'WP_009144832.1','scpB':'WP_009145658.1','scpC':'WP_009145653.1'}
q = load_faa(T + r'\tables2\data\GCF_000188175.1_ASM18817v1_protein.faa.gz', set(Q.values()))
ps = ''.join(str(r.seq) for r in SeqIO.parse(T + r'\fsdb_figshare\PS.Chromosome.fasta', 'fasta')).upper()
L_gen = len(ps)
al = PairwiseAligner()
al.substitution_matrix = substitution_matrices.load('BLOSUM62')
al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "local"
rows = []
for name, acc in Q.items():
    qq = q[acc]; k = 8
    seeds = {}
    for i in range(len(qq) - k + 1): seeds.setdefault(qq[i:i+k], []).append(i)
    best = None
    for strand in ("+", "-"):
        s = ps if strand == "+" else ps.translate(COMP)[::-1]
        for f in range(3):
            prot = str(Seq(s[f:]).translate())
            hits = []
            for sd in seeds:
                j = prot.find(sd)
                while j >= 0:
                    hits.append(j); j = prot.find(sd, j + 1)
            if not hits: continue
            hits.sort()
            for h in hits[:20]:
                a = max(0, h - 40); b = min(len(prot), h + len(qq) + 40)
                r = al.align(qq, prot[a:b])
                if r and (best is None or r[0].score > best[0]):
                    best = (r[0].score, strand, f, a, b, r[0])
    sc, strand, f, a, b, ali = best
    ta = ali.aligned[1]
    aa_s = a + int(ta[0][0]); aa_e = a + int(ta[-1][1])
    rc_s = aa_s * 3 + f; rc_e = aa_e * 3 + f
    if strand == '+':
        fwd_s, fwd_e = rc_s, rc_e
    else:
        fwd_s, fwd_e = L_gen - rc_e, L_gen - rc_s
    idn = sum(1 for x, y in zip(ali[0], ali[1]) if x == y and x != '-')
    rows.append((name, round(100.0*idn/len(ali[0]), 4), len(ali[0]), strand, fwd_s, fwd_e))
    print(f'{name}: {rows[-1][1]}% / {len(ali[0])} aa | strand {strand} | 正向坐标 {fwd_s:,}-{fwd_e:,}')
print('')
pos = sorted((r[4], r[5], r[0]) for r in rows)
print('按正向坐标排序:', [(n, s, e) for s, e, n in pos])
for i in range(len(pos) - 1):
    gap = pos[i+1][0] - pos[i][1]
    print(f'  间隔 {pos[i][2]} -> {pos[i+1][2]}: {gap:,} bp')
span = pos[-1][1] - pos[0][0]
print(f'  三基因总跨度: {span:,} bp')