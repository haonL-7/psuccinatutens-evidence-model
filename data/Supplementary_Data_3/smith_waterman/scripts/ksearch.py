
# -*- coding: utf-8 -*-
"""k-mer prefilter + local pairwise refinement search engine (self-built; not BLAST).

Terminology used throughout the outputs:
  prefilter stage : split the query into distinct k-mers, look each k-mer up in an
                    index of the target proteome, count shared distinct k-mers per
                    target, keep the top N targets.
  refinement stage: pair the query with each surviving target using
                    Bio.Align.PairwiseAligner (local, BLOSUM62, open -11, extend -1)
                    and derive identity / alignment length / query coverage / score.
  E-value         : Karlin-Altschul ESTIMATE for that same scoring system,
                    E = K * m * n * exp(-lambda * S_raw), lambda = 0.267, K = 0.041,
                    m = query length, n = total residues of the target proteome.
"""
import gzip, json, math, os, sys, time
from collections import Counter

from Bio import Align
from Bio.Align import substitution_matrices

ALLOWED = set("ARNDCQEGHILKMFPSTWYVBZX")
K_DEFAULT = 4
ALT_K     = 5
TOPN      = 50
LAMBDA    = 0.267
KPARAM    = 0.041
THRESH    = dict(evalue=1e-5, identity=30.0, coverage=70.0)

ALIGNER = Align.PairwiseAligner()
ALIGNER.mode = "local"
ALIGNER.substitution_matrix = substitution_matrices.load("BLOSUM62")
ALIGNER.open_gap_score = -11
ALIGNER.extend_gap_score = -1

def read_fasta_gz(path):
    seqs, name, chunks = {}, None, []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs

def sanitize(seq):
    """Map residues outside the BLOSUM62 alphabet (U/O/J/stop) to X."""
    return "".join(c if c in ALLOWED else "X" for c in seq)

def kmers_of(seq, k):
    return {seq[i:i+k] for i in range(len(seq) - k + 1) if "X" not in seq[i:i+k] and "U" not in seq[i:i+k]}

def build_index(proteome, k):
    inv = {}
    for i, acc in enumerate(proteome):
        for km in kmers_of(proteome[acc], k):
            inv.setdefault(km, []).append(i)
    return inv

def refine(qseq, tseq):
    alns = ALIGNER.align(qseq, tseq)
    if len(alns) == 0:
        return None
    a = alns[0]
    q_row, t_row = str(a[0]), str(a[1])
    cols = len(q_row)
    if cols == 0:
        return None
    identical = sum(1 for i in range(cols) if q_row[i] == t_row[i] and q_row[i] != "-")
    q_aligned = sum(1 for c in q_row if c != "-")
    raw = float(a.score)
    m = len(qseq)
    return dict(raw_score=raw, aln_len=cols, identical=identical,
                identity_pct=round(100.0 * identical / cols, 1),
                q_aligned=q_aligned, coverage_pct=round(100.0 * q_aligned / m, 1))

def evalue(raw, m, n):
    return KPARAM * m * n * math.exp(-LAMBDA * raw)

def bit_score(raw):
    return (LAMBDA * raw - math.log(KPARAM)) / math.log(2.0)

def fmt_e(x):
    return "0.0" if x < 1e-300 else "%.3g" % x

def passes(identity_pct, coverage_pct, e_str):
    return float(e_str) < THRESH["evalue"] and identity_pct >= THRESH["identity"] and coverage_pct >= THRESH["coverage"]

class Searcher:
    def __init__(self, faa_paths, cds_tsv_dir, outdir):
        self.prot = {}
        self.nonstandard = {}
        for g, p in faa_paths.items():
            raw = read_fasta_gz(p)
            self.nonstandard[g] = sum(1 for s in raw.values() for c in s if c not in ALLOWED)
            self.prot[g] = {a: sanitize(s) for a, s in raw.items()}
        self.dbn = {g: sum(len(s) for s in d.values()) for g, d in self.prot.items()}
        self.ann = {}
        for g in self.prot:
            self.ann[g] = {}
            with open(os.path.join(cds_tsv_dir, g + "_cds.tsv"), encoding="utf-8") as fh:
                hdr = fh.readline().rstrip("\n").split("\t")
                for line in fh:
                    d = dict(zip(hdr, line.rstrip("\n").split("\t")))
                    self.ann[g][d["protein_id"]] = d
        self.index = {k: {g: build_index(self.prot[g], k) for g in self.prot} for k in (K_DEFAULT, ALT_K)}
        self.outdir = outdir
        os.makedirs(outdir + "/candidates", exist_ok=True)
        os.makedirs(outdir + "/exhaustive", exist_ok=True)

    def _hit(self, gname, acc, met, m, n, raw_extra=None):
        a = self.ann[gname].get(acc, {})
        e = evalue(met["raw_score"], m, n)
        row = dict(accession=acc, locus_tag=a.get("locus_tag", ""), gene=a.get("gene", ""), product=a.get("product", ""),
                   location=(f"{a.get('contig','')}:{a.get('start','')}-{a.get('end','')}({a.get('strand','')})" if a else ""),
                   target_len=len(self.prot[gname][acc]), aln_len=met["aln_len"], identity_pct=met["identity_pct"],
                   coverage_pct=met["coverage_pct"], raw_score=round(met["raw_score"], 1),
                   bit_score=round(bit_score(met["raw_score"]), 1), evalue=fmt_e(e))
        row["pass"] = passes(row["identity_pct"], row["coverage_pct"], row["evalue"])
        if raw_extra:
            row.update(raw_extra)
        return row

    def candidates(self, qseq, gname, k):
        qk = kmers_of(qseq, k)
        inv = self.index[k][gname]
        cnt = Counter()
        for km in qk:
            for i in inv.get(km, ()):
                cnt[i] += 1
        accs = list(self.prot[gname])
        ranked = sorted(cnt.items(), key=lambda kv: (-kv[1], -len(self.prot[gname][accs[kv[0]]]), accs[kv[0]]))
        return [(accs[i], s) for i, s in ranked]

    def run_query(self, qtag, qdesc, qseq, gname, topn=TOPN, k=K_DEFAULT, exhaustive=False):
        n, m = self.dbn[gname], len(qseq)
        t0 = time.time()
        cand = self.candidates(qseq, gname, k)
        sel = cand[:topn]
        rows = []
        for rank, (acc, seeds) in enumerate(sel, 1):
            met = refine(qseq, self.prot[gname][acc])
            if met is None:
                continue
            rows.append(self._hit(gname, acc, met, m, n, {"query": qtag, "target_db": gname, "rank": rank,
                                                          "seeds": seeds, "k": k, "topn": topn}))
        rows.sort(key=lambda r: (-r["raw_score"], -r["seeds"]))
        for i, r in enumerate(rows, 1):
            r["score_rank"] = i
        cpath = f"{self.outdir}/candidates/{qtag}__vs__{gname}__k{k}_top{topn}.tsv"
        cols = ["query","target_db","rank","score_rank","accession","locus_tag","gene","product","location","target_len",
                "seeds","aln_len","identity_pct","coverage_pct","raw_score","bit_score","evalue","pass","k","topn"]
        with open(cpath, "w", encoding="utf-8") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        res = dict(query=qtag, description=qdesc, target_db=gname, query_len=m, db_residues=n, seeds_k=k, topn=topn,
                   n_candidates=len(sel), n_scored=len(rows), n_passing=sum(1 for r in rows if r["pass"]),
                   best=rows[0] if rows else None, table=cpath, seconds=round(time.time() - t0, 1))
        if exhaustive:
            t1 = time.time()
            ex = []
            for acc in self.prot[gname]:
                met = refine(qseq, self.prot[gname][acc])
                if met is None:
                    continue
                ex.append(self._hit(gname, acc, met, m, n))
            ex.sort(key=lambda r: -r["raw_score"])
            epath = f"{self.outdir}/exhaustive/{qtag}__vs__{gname}__no_prefilter.tsv"
            ecols = ["accession","locus_tag","gene","product","location","target_len","aln_len","identity_pct",
                     "coverage_pct","raw_score","bit_score","evalue","pass"]
            with open(epath, "w", encoding="utf-8") as fh:
                fh.write("rank\t" + "\t".join(ecols) + "\n")
                for i, r in enumerate(ex, 1):
                    fh.write(str(i) + "\t" + "\t".join(str(r[c]) for c in ecols) + "\n")
            res["exhaustive"] = dict(table=epath, n_scored=len(ex),
                                     n_passing=sum(1 for r in ex if r["pass"]),
                                     best=ex[0] if ex else None, seconds=round(time.time() - t1, 1),
                                     same_best_as_prefiltered=bool(ex and rows and ex[0]["accession"] == rows[0]["accession"]))
        return res
