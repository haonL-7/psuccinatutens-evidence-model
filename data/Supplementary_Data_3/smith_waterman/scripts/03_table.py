# Paths: set SW_DATA to the directory holding the three RefSeq assemblies (public;
# accessions in Supplementary Methods) and SW_OUT to a writable working directory.

# -*- coding: utf-8 -*-
"""Step 3: assemble Table_S2_new.tsv and Table_S2_new.docx from the recorded search
outputs. Every numeric cell carries the outputs file and line it was read from."""
import csv, json, os, re, sys
sys.stdout.reconfigure(encoding="utf-8")

OUT, OUTP = os.environ.get("SW_OUT", "sw_out"), os.environ.get("SW_OUT", "sw_out") + "/outputs"
S2 = json.load(open(OUTP + "/02_search_summary.json"))
S2B = json.load(open(OUTP + "/02b_extra_summary.json"))

RES = {(r["query"], r["target_db"]): r for r in S2["results"] + S2B["extra"]}

def rel(path):
    return os.path.relpath(path, OUT).replace("\\", "/")

def table_rows(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def locate(path, pred):
    """Return (1-based line number, row) of the first data row matching pred."""
    for i, row in enumerate(table_rows(path), start=2):
        if pred(row):
            return i, row
    return None, None

def locus_list(genome, acc):
    """All locus tags carrying this protein accession in the genome annotation."""
    tags = []
    with open(f"{OUT}/refs/{genome}_cds.tsv", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if d["protein_id"] == acc:
                tags.append((d["locus_tag"], f"{d['contig']}:{d['start']}-{d['end']} ({d['strand']})", d["aa_len"]))
    return tags

# ---------- row specification ----------
# mode "best": use the best hit of that search; mode "exhaustive": use the
# prefilter-free best hit; mode "hit": pick a specific accession from that search.
SPEC = [
 dict(block="A", gene="sbm / scpA", enzyme="Methylmalonyl-CoA mutase", ec="EC 5.4.99.2",
      qtag="YIT12067_scpA_HMPREF9443_RS02025", qgenome="YIT12067", target="JCM30894", mode="best",
      interp="Reciprocal best hit (forward direction)"),
 dict(block="A", gene="sbm / scpA", enzyme="Methylmalonyl-CoA mutase", ec="EC 5.4.99.2",
      qtag="JCM30894_scpA_PFJ30894_RS04260", qgenome="JCM30894", target="YIT12067", mode="best",
      interp="Reciprocal best hit (reverse direction)"),
 dict(block="A", gene="scpB / argK", enzyme="Methylmalonyl-CoA decarboxylase (Na+-translocating)", ec="EC 7.2.4.3",
      qtag="YIT12067_scpB_HMPREF9443_RS06035", qgenome="YIT12067", target="JCM30894", mode="best",
      interp="Reciprocal best hit; the hit protein is encoded twice (PFJ30894_RS04435 and RS04455, one shared accession)"),
 dict(block="A", gene="scpB / argK", enzyme="Methylmalonyl-CoA decarboxylase (Na+-transporting)", ec="EC 7.2.4.3",
      qtag="JCM30894_scpB_PFJ30894_RS04435", qgenome="JCM30894", target="YIT12067", mode="best",
      interp="Reciprocal best hit (reverse direction); copy 2 (RS04455) gives the same numbers"),
 dict(block="A", gene="scpC / ygfH", enzyme="Propionyl-CoA:succinate CoA transferase", ec="EC 2.8.3.27",
      qtag="YIT12067_scpC_HMPREF9443_RS06010", qgenome="YIT12067", target="JCM30894", mode="best",
      interp="Reciprocal best hit (forward direction)"),
 dict(block="A", gene="scpC / ygfH", enzyme="Propionyl-CoA:succinate CoA transferase", ec="EC 2.8.3.27",
      qtag="JCM30894_scpC_PFJ30894_RS04410", qgenome="JCM30894", target="YIT12067", mode="best",
      interp="Reciprocal best hit (reverse direction)"),
 dict(block="B", gene="pduC", enzyme="Propanediol dehydratase, large subunit", ec="EC 4.2.1.28",
      qtag="LT2_pduC_STM2040", qgenome="LT2", target="YIT12067", mode="exhaustive",
      interp="Not detected: best value in the whole proteome, far below all three thresholds"),
 dict(block="B", gene="pduC", enzyme="Propanediol dehydratase, large subunit", ec="EC 4.2.1.28",
      qtag="LT2_pduC_STM2040", qgenome="LT2", target="JCM30894", mode="exhaustive",
      interp="Not detected: best value in the whole proteome, far below all three thresholds"),
 dict(block="B", gene="pduC", enzyme="Propanediol dehydratase, large subunit", ec="EC 4.2.1.28",
      qtag="LT2_pduC_STM2040", qgenome="LT2", target="LT2", mode="best",
      interp="Positive control (self-hit): pipeline recovers the query exactly"),
 dict(block="B", gene="pduD", enzyme="Propanediol dehydratase, medium subunit", ec="EC 4.2.1.28",
      qtag="LT2_pduD_STM2041", qgenome="LT2", target="YIT12067", mode="exhaustive",
      interp="Not detected: best value in the whole proteome, far below all three thresholds"),
 dict(block="B", gene="pduD", enzyme="Propanediol dehydratase, medium subunit", ec="EC 4.2.1.28",
      qtag="LT2_pduD_STM2041", qgenome="LT2", target="JCM30894", mode="exhaustive",
      interp="Not detected: best value in the whole proteome, far below all three thresholds"),
 dict(block="B", gene="pduD", enzyme="Propanediol dehydratase, medium subunit", ec="EC 4.2.1.28",
      qtag="LT2_pduD_STM2041", qgenome="LT2", target="LT2", mode="best",
      interp="Positive control (self-hit): pipeline recovers the query exactly"),
 dict(block="B", gene="pduE", enzyme="Propanediol dehydratase, small subunit", ec="EC 4.2.1.28",
      qtag="LT2_pduE_STM2042", qgenome="LT2", target="YIT12067", mode="exhaustive",
      interp="Not detected: best value in the whole proteome, far below all three thresholds"),
 dict(block="B", gene="pduE", enzyme="Propanediol dehydratase, small subunit", ec="EC 4.2.1.28",
      qtag="LT2_pduE_STM2042", qgenome="LT2", target="JCM30894", mode="exhaustive",
      interp="Not detected: best value in the whole proteome, far below all three thresholds"),
 dict(block="B", gene="pduE", enzyme="Propanediol dehydratase, small subunit", ec="EC 4.2.1.28",
      qtag="LT2_pduE_STM2042", qgenome="LT2", target="LT2", mode="best",
      interp="Positive control (self-hit): pipeline recovers the query exactly"),
 dict(block="C", gene="control 1", enzyme="YIT 12067 pduL (retained pdu-locus remnant) vs LT2", ec="",
      qtag="YIT12067_pduL_HMPREF9443_RS00975", qgenome="YIT12067", target="LT2", mode="best",
      interp="Sensitivity control: a genuine 45%-identity cross-species homolog is detected"),
 dict(block="C", gene="control 2", enzyme="LT2 pduL vs YIT 12067 proteome", ec="",
      qtag="LT2_pduL_STM2047", qgenome="LT2", target="YIT12067", mode="best",
      interp="Sensitivity control (reciprocal): recovers the same pduL remnant"),
 dict(block="C", gene="control 3", enzyme="LT2 pduL vs JCM 30894 proteome", ec="",
      qtag="LT2_pduL_STM2047_vsJCM", qgenome="LT2", target="JCM30894", mode="best",
      interp="Sensitivity control: JCM 30894 also retains a detectable pduL remnant"),
 dict(block="C", gene="control 4", enzyme="YIT 12067 scpC vs the JCM 30894 gene carrying the same annotation", ec="",
      qtag="YIT12067_scpC_HMPREF9443_RS06010", qgenome="YIT12067", target="JCM30894", mode="hit",
      hit="WP_046430697.1",
      interp="Annotation trap: same product text as the YIT gene, yet only 49.7% identity; not the ortholog"),
 dict(block="C", gene="control 5", enzyme="JCM 30894 'succinate CoA transferase' PFJ30894_RS03730 vs YIT 12067", ec="",
      qtag="JCM30894_scpC_PFJ30894_RS03730", qgenome="JCM30894", target="YIT12067", mode="best",
      interp="Its true ortholog is HMPREF9443_RS06120, but coverage (60.1%) fails the 70% rule"),
]

QUERY_META = {}
for m in json.load(open(OUT + "/refs/scp_queries.json")) + [dict(tag=x["tag"], genome="LT2", protein_id=x["protein_id"],
                                                                 aa_len=x["aa_len"]) for x in json.load(open(OUT + "/refs/PduCDE_LT2.json"))]:
    QUERY_META[m["tag"]] = m
for tag, g, acc in (("YIT12067_pduL_HMPREF9443_RS00975", "YIT12067", "WP_021720810.1"),
                    ("LT2_pduL_STM2047", "LT2", "NP_460992.1"),
                    ("LT2_pduL_STM2047_vsJCM", "LT2", "NP_460992.1"),
                    ("JCM30894_scpC_PFJ30894_RS04410", "JCM30894", "WP_021718261.1"),
                    ("JCM30894_scpAalt_PFJ30894_RS04255", "JCM30894", "WP_125669125.1"),
                    ("JCM30894_scpB_PFJ30894_RS04455", "JCM30894", "WP_044491883.1"),
                    ("YIT12067_scpCalt_HMPREF9443_RS06120", "YIT12067", "WP_009145677.1"),
                    ("YIT12067_scpAalt_HMPREF9443_RS06015", "YIT12067", "WP_040565119.1")):
    QUERY_META[tag] = dict(tag=tag, genome=g, protein_id=acc, aa_len=len(""))

rows = []
for spec in SPEC:
    res = RES.get((spec["qtag"], spec["target"]))
    assert res is not None, (spec["qtag"], spec["target"])
    if spec["mode"] == "exhaustive":
        src_table = res["exhaustive"]["table"]
        hit = res["exhaustive"]["best"]
        if spec.get("hit"):
            _, hit = locate(src_table, lambda r, a=spec["hit"]: r["accession"] == a)
        line, hit_row = locate(src_table, lambda r, a=hit["accession"]: r["accession"] == a)
        prefilter_best = res["best"]
    else:
        src_table = res["table"]
        if spec["mode"] == "hit":
            line, hit_row = locate(src_table, lambda r, a=spec["hit"]: r["accession"] == a)
        else:
            line, hit_row = locate(src_table, lambda r, a=res["best"]["accession"]: r["accession"] == a)
        hit = hit_row
        prefilter_best = res["best"]
    q = QUERY_META[spec["qtag"]]
    qacc = q["protein_id"]
    qlen = res["query_len"]
    qtags = locus_list(spec["qgenome"], qacc)
    hit_tags = locus_list(spec["target"], hit["accession"])
    rows.append(dict(
        block=spec["block"], gene=spec["gene"], enzyme=spec["enzyme"], ec=spec["ec"],
        query_genome=spec["qgenome"], query_locus="; ".join(t[0] for t in qtags) or "(plasmid/unplaced)",
        query_protein=qacc, query_len=qlen,
        target=spec["target"], hit_locus="; ".join(t[0] for t in hit_tags),
        hit_protein=hit["accession"], hit_len=hit["target_len"], hit_location=hit["location"],
        identity_pct=float(hit["identity_pct"]), aln_len=int(hit["aln_len"]), coverage_pct=float(hit["coverage_pct"]),
        bit_score=float(hit["bit_score"]), evalue=hit["evalue"], raw_score=float(hit["raw_score"]),
        verdict=("pass" if float(hit["evalue"]) < 1e-5 and float(hit["identity_pct"]) >= 30 and float(hit["coverage_pct"]) >= 70 else "fail"),
        interp=spec["interp"], source=f"{rel(src_table)}:{line}",
        prefilter_best=f"{prefilter_best['accession']} (E={prefilter_best['evalue']}, id={prefilter_best['identity_pct']}%, cov={prefilter_best['coverage_pct']}%)"))

# ---------- TSV ----------
cols = ["block","gene","enzyme","ec","query_genome","query_locus","query_protein","query_len","target",
        "hit_locus","hit_protein","hit_len","hit_location","identity_pct","aln_len","coverage_pct",
        "raw_score","bit_score","evalue","threshold_verdict","interpretation","source_row","prefilter_top50_best"]
with open(OUT + "/Table_S2_new.tsv", "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(cols)
    for r in rows:
        w.writerow([r["block"], r["gene"], r["enzyme"], r["ec"], r["query_genome"], r["query_locus"],
                    r["query_protein"], r["query_len"], r["target"], r["hit_locus"], r["hit_protein"], r["hit_len"],
                    r["hit_location"], r["identity_pct"], r["aln_len"], r["coverage_pct"], r["raw_score"],
                    r["bit_score"], r["evalue"], r["verdict"], r["interp"], r["source"], r["prefilter_best"]])


json.dump(rows, open(OUTP + "/table_rows.json", "w"), indent=1)
print("TSV written with", len(rows), "rows; rows dumped to outputs/table_rows.json")
