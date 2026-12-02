# Paths: set SW_DATA to the directory holding the three RefSeq assemblies (public;
# accessions in Supplementary Methods) and SW_OUT to a writable working directory.

# -*- coding: utf-8 -*-
"""Step 2b: reciprocal/paralog checks, CoA-transferase candidate matrix, and a
second sensitivity control (a genuine cross-species low-identity homolog)."""
import os
import json, sys, time
sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ksearch as KS

DATA = os.environ.get("SW_DATA", "data")
OUT, OUTP = os.environ.get("SW_OUT", "sw_out"), os.environ.get("SW_OUT", "sw_out") + "/outputs"
FAA = {
    "YIT12067": DATA + "/GCF_000188175.1_ASM18817v1_protein.faa.gz",
    "JCM30894": DATA + "/GCF_003945365.1_PFJ30894_01_protein.faa.gz",
    "LT2":      DATA + "/GCF_000006945.2_ASM694v2_protein.faa.gz",
}
S = KS.Searcher(FAA, OUT + "/refs", OUTP)
t0 = time.time()

def seq_of(g, acc):
    return S.prot[g][acc]

EXTRA = [
    ("JCM30894_scpC_PFJ30894_RS04410", "JCM30894", "WP_021718261.1", "YIT12067",
     "JCM 30894 CoA-transferase family protein (PFJ30894_RS04410, WP_021718261.1) vs YIT 12067 proteome"),
    ("JCM30894_scpAalt_PFJ30894_RS04255", "JCM30894", "WP_125669125.1", "YIT12067",
     "JCM 30894 methylmalonyl-CoA mutase family protein (PFJ30894_RS04255, WP_125669125.1) vs YIT 12067 proteome"),
    ("JCM30894_scpB_PFJ30894_RS04455", "JCM30894", "WP_044491883.1", "YIT12067",
     "JCM 30894 scpB/mmdA copy 2 (PFJ30894_RS04455, WP_044491883.1) vs YIT 12067 proteome"),
    ("YIT12067_scpCalt_HMPREF9443_RS06120", "YIT12067", "WP_009145677.1", "JCM30894",
     "YIT 12067 CoA-transferase family protein (HMPREF9443_RS06120, WP_009145677.1) vs JCM 30894 proteome"),
    ("YIT12067_scpAalt_HMPREF9443_RS06015", "YIT12067", "WP_040565119.1", "JCM30894",
     "YIT 12067 second cobalamin-dependent mutase (HMPREF9443_RS06015, WP_040565119.1) vs JCM 30894 proteome"),
    ("YIT12067_pduL_HMPREF9443_RS00975", "YIT12067", "WP_021720810.1", "LT2",
     "control 2: YIT 12067 pduL (HMPREF9443_RS00975, WP_021720810.1) vs LT2 proteome - genuine cross-species homolog"),
    ("LT2_pduL_STM2047", "LT2", "NP_460992.1", "YIT12067",
     "control 3: LT2 pduL (STM2047, NP_460992.1) vs YIT 12067 proteome - does the retained pduL remnant show up?"),
    ("LT2_pduL_STM2047_vsJCM", "LT2", "NP_460992.1", "JCM30894",
     "control 3: LT2 pduL (STM2047, NP_460992.1) vs JCM 30894 proteome - does the retained pduL remnant show up?"),
]
extra_res = []
for qtag, gq, acc, gt, desc in EXTRA:
    r = S.run_query(qtag, desc, seq_of(gq, acc), gt)
    extra_res.append(r)
    b = r["best"]
    print(f"[extra] {qtag} -> {gt}: {b['accession']} {b['locus_tag']} id={b['identity_pct']} cov={b['coverage_pct']} "
          f"aln={b['aln_len']} E={b['evalue']} pass={b['pass']} ({r['seconds']}s)")

# ---- all-vs-all matrix over every CoA-transferase-annotated CDS in both genomes ----
import re
def coa_set(g):
    out = []
    for acc, d in S.ann[g].items():
        if acc and re.search(r"CoA[- ]transferase", d["product"], re.I):
            out.append(acc)
    return sorted(out, key=lambda a: (S.ann[g][a]["contig"], int(S.ann[g][a]["start"])))

matrix, ids = [], {}
for g in ("YIT12067", "JCM30894"):
    ids[g] = coa_set(g)
    print(f"[matrix] {g}: {len(ids[g])} CoA-transferase-annotated CDS")

rows = []
for gq in ("YIT12067", "JCM30894"):
    gt = "JCM30894" if gq == "YIT12067" else "YIT12067"
    n = S.dbn[gt]
    for acc_q in ids[gq]:
        m = len(S.prot[gq][acc_q])
        met = KS.refine(S.prot[gq][acc_q], S.prot[gt][ids[gt][0]]) if False else None
        scored = []
        for acc_t in ids[gt]:
            met = KS.refine(S.prot[gq][acc_q], S.prot[gt][acc_t])
            if met is None:
                continue
            scored.append((met, acc_t))
        scored.sort(key=lambda x: -x[0]["raw_score"])
        if not scored:
            continue
        met, acc_t = scored[0]
        a_q, a_t = S.ann[gq][acc_q], S.ann[gt][acc_t]
        rows.append(dict(query_genome=gq, query_accession=acc_q, query_locus=a_q["locus_tag"],
                         query_product=a_q["product"], query_len=m,
                         target_genome=gt, target_accession=acc_t, target_locus=a_t["locus_tag"],
                         target_product=a_t["product"], target_location=f"{a_t['contig']}:{a_t['start']}-{a_t['end']}{a_t['strand']}",
                         aln_len=met["aln_len"], identity_pct=met["identity_pct"], coverage_pct=met["coverage_pct"],
                         raw_score=round(met["raw_score"],1), evalue=KS.fmt_e(KS.evalue(met["raw_score"], m, n))))
with open(OUTP + "/coa_transferase_best_pairs.tsv", "w", encoding="utf-8") as fh:
    cols = ["query_genome","query_accession","query_locus","query_product","query_len","target_genome","target_accession",
            "target_locus","target_product","target_location","aln_len","identity_pct","coverage_pct","raw_score","evalue"]
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
for r in rows:
    print(f"[matrix] {r['query_accession']}({r['query_locus']}) -> {r['target_accession']}({r['target_locus']}) "
          f"id={r['identity_pct']} cov={r['coverage_pct']} E={r['evalue']}")

json.dump(dict(generated=time.strftime("%Y-%m-%dT%H:%M:%S"),
               extra=extra_res, coa_candidates={g: [(a, S.ann[g][a]["locus_tag"]) for a in ids[g]] for g in ids},
               coa_best_pairs=rows, total_seconds=round(time.time()-t0, 1)),
          open(OUTP + "/02b_extra_summary.json", "w"), indent=1)
print("total", round(time.time()-t0, 1), "s")
