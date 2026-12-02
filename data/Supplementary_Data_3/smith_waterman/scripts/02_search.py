# Paths: set SW_DATA to the directory holding the three RefSeq assemblies (public;
# accessions in Supplementary Methods) and SW_OUT to a writable working directory.

# -*- coding: utf-8 -*-
"""Step 2 driver: designated scp pairwise searches, pduCDE searches (with positive
control and prefilter-free controls), and the k / N sensitivity check."""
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
t_build = time.time()
S = KS.Searcher(FAA, OUT + "/refs", OUTP)
build_s = round(time.time() - t_build, 1)

scp = json.load(open(OUT + "/refs/scp_queries.json"))
pdu = json.load(open(OUT + "/refs/PduCDE_LT2.json"))
scp_seq = {m["tag"]: S.prot[m["genome"]][m["protein_id"]] for m in scp}
pdu_seq = {m["tag"]: S.prot["LT2"][m["protein_id"]] for m in pdu}

DESIGNATED = {
    "YIT12067_scpA_HMPREF9443_RS02025": ("JCM30894", "YIT 12067 scpA (HMPREF9443_RS02025, WP_009144832.1) vs JCM 30894 proteome"),
    "YIT12067_scpB_HMPREF9443_RS06035": ("JCM30894", "YIT 12067 scpB/mmdA (HMPREF9443_RS06035, WP_009145658.1) vs JCM 30894 proteome"),
    "YIT12067_scpC_HMPREF9443_RS06010": ("JCM30894", "YIT 12067 scpC (HMPREF9443_RS06010, WP_009145653.1) vs JCM 30894 proteome"),
    "JCM30894_scpA_PFJ30894_RS04260": ("YIT12067", "JCM 30894 scpA (PFJ30894_RS04260, WP_125669126.1) vs YIT 12067 proteome"),
    "JCM30894_scpB_PFJ30894_RS04435": ("YIT12067", "JCM 30894 scpB/mmdA copy 1 (PFJ30894_RS04435, WP_044491883.1) vs YIT 12067 proteome"),
    "JCM30894_scpB_PFJ30894_RS01595": ("YIT12067", "JCM 30894 second mmdA (PFJ30894_RS01595, WP_125669912.1) vs YIT 12067 proteome"),
    "JCM30894_scpC_PFJ30894_RS03730": ("YIT12067", "JCM 30894 succinate CoA transferase (PFJ30894_RS03730, WP_046430697.1) vs YIT 12067 proteome"),
}
results, t0 = [], time.time()
for qtag, (gname, desc) in DESIGNATED.items():
    r = S.run_query(qtag, desc, scp_seq[qtag], gname)
    results.append(r)
    b = r["best"]
    print(f"[scp] {qtag} -> {gname}: {b['accession']} {b['locus_tag']} id={b['identity_pct']} cov={b['coverage_pct']} "
          f"aln={b['aln_len']} E={b['evalue']} ({r['seconds']}s)")

for m_ in pdu:
    qtag = m_["tag"]
    for gname in ("YIT12067", "JCM30894", "LT2"):
        r = S.run_query(qtag, f"LT2 {m_['gene']} ({m_['protein_id']}, {m_['aa_len']} aa) vs {gname} proteome",
                        pdu_seq[qtag], gname, exhaustive=(gname != "LT2"))
        results.append(r)
        b, ex = r["best"], r.get("exhaustive", {}).get("best")
        print(f"[pdu] {qtag} -> {gname}: prefilter_best={b['accession']} id={b['identity_pct']} cov={b['coverage_pct']} E={b['evalue']}"
              + (f" | no-prefilter best={ex['accession']} id={ex['identity_pct']} cov={ex['coverage_pct']} E={ex['evalue']} same={r['exhaustive']['same_best_as_prefiltered']}" if ex else "")
              + f" ({r['seconds']}s)")

sens = []
for qtag, gname in [("YIT12067_scpC_HMPREF9443_RS06010", "JCM30894"), ("LT2_pduC_STM2040", "YIT12067"),
                    ("LT2_pduC_STM2040", "LT2"), ("LT2_pduE_STM2042", "JCM30894")]:
    seq = pdu_seq.get(qtag) or scp_seq[qtag]
    runs = {cfg: S.run_query(qtag, "sensitivity", seq, gname, topn=n, k=k)
            for cfg, (k, n) in {"k4_top50": (4, 50), "k5_top50": (5, 50), "k4_top200": (4, 200)}.items()}
    accs = {cfg: r["best"]["accession"] for cfg, r in runs.items()}
    sens.append(dict(query=qtag, target_db=gname, best_by_config=accs,
                     identical_best=len(set(accs.values())) == 1,
                     n_passing={cfg: r["n_passing"] for cfg, r in runs.items()}))
    print("[sens]", sens[-1])

json.dump(dict(generated=time.strftime("%Y-%m-%dT%H:%M:%S"), engine_build_seconds=build_s,
               nonstandard_residues=S.nonstandard,
               params=dict(K_DEFAULT=KS.K_DEFAULT, ALT_K=KS.ALT_K, TOPN=KS.TOPN, LAMBDA=KS.LAMBDA,
                           KPARAM=KS.KPARAM, THRESH=KS.THRESH,
                           aligner=dict(matrix="BLOSUM62", mode="local", open_gap_score=-11, extend_gap_score=-1)),
               db_residues=S.dbn, results=results, sensitivity=sens,
               total_seconds=round(time.time() - t0, 1)),
          open(OUTP + "/02_search_summary.json", "w"), indent=1)
print("build", build_s, "s; total", round(time.time() - t0, 1), "s")
