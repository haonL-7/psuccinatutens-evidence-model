# Paths: set SW_DATA to the directory holding the three RefSeq assemblies (public;
# accessions in Supplementary Methods) and SW_OUT to a writable working directory.

# -*- coding: utf-8 -*-
"""Step 1: verify local data, parse annotation, locate target genes, emit query sets."""
import gzip, hashlib, json, os, re, sys, time

sys.stdout.reconfigure(encoding="utf-8")
DATA = os.environ.get("SW_DATA", "data")
OUT  = os.environ.get("SW_OUT", "sw_out")
REFS = OUT + "/refs"
OUTP = OUT + "/outputs"
os.makedirs(REFS, exist_ok=True)
os.makedirs(OUTP + "/gff", exist_ok=True)

GENOMES = {
    "YIT12067": dict(assembly="GCF_000188175.1", asm_name="ASM18817v1", taxon="Phascolarctobacterium succinatutens YIT 12067 (type strain)",
                     gff="GCF_000188175.1_ASM18817v1_genomic.gff.gz", faa="GCF_000188175.1_ASM18817v1_protein.faa.gz",
                     md5="YIT12067_md5checksums.txt"),
    "JCM30894": dict(assembly="GCF_003945365.1", asm_name="PFJ30894_01", taxon="Phascolarctobacterium faecium JCM 30894",
                     gff="GCF_003945365.1_PFJ30894_01_genomic.gff.gz", faa="GCF_003945365.1_PFJ30894_01_protein.faa.gz",
                     md5="JCM30894_md5checksums.txt"),
    "LT2":      dict(assembly="GCF_000006945.2", asm_name="ASM694v2", taxon="Salmonella enterica subsp. enterica serovar Typhimurium str. LT2",
                     gff="GCF_000006945.2_ASM694v2_genomic.gff.gz", faa="GCF_000006945.2_ASM694v2_protein.faa.gz",
                     md5="LT2_md5checksums.txt"),
}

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

def attrs(s):
    d = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d

def parse_gff(path, prot_lens):
    rows, missing = [], 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            a = attrs(p[8])
            pid = a.get("protein_id", "")
            rows.append(dict(contig=p[0], start=int(p[3]), end=int(p[4]), strand=p[6],
                             locus_tag=a.get("locus_tag", ""), protein_id=pid,
                             gene=a.get("gene", ""), product=a.get("product", ""),
                             ec=a.get("EC_number", a.get("ec_number", "")),
                             pseudo=a.get("pseudo", ""),
                             aa_len=len(prot_lens.get(pid, "")) if pid else 0))
            if pid and pid not in prot_lens:
                missing += 1
    return rows, missing

# ---------- 1. md5 verification ----------
def md5_file(path, blocksize=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(blocksize), b""):
            h.update(blk)
    return h.hexdigest()

md5_report = []
for gname, g in GENOMES.items():
    md5path = os.path.join(DATA, g["md5"])
    published = {}
    if os.path.exists(md5path):
        for line in open(md5path, encoding="utf-8", errors="replace"):
            parts = line.split()
            if len(parts) == 2:
                published[os.path.basename(parts[1])] = parts[0]
    for fname in (g["faa"], g["gff"], g["gff"].replace("_genomic.gff.gz", "_genomic.fna.gz")):
        local = os.path.join(DATA, fname)
        if not os.path.exists(local):
            md5_report.append(dict(genome=gname, file=fname, status="MISSING"))
            continue
        obs = md5_file(local)
        exp = published.get(fname)
        md5_report.append(dict(genome=gname, file=fname, observed_md5=obs, published_md5=exp,
                               bytes=os.path.getsize(local),
                               status=("MATCH" if exp and exp == obs else ("NO_REFERENCE" if not exp else "MISMATCH"))))

# ---------- 2. proteomes + annotation ----------
prot, cds, tsum = {}, {}, {}
for gname, g in GENOMES.items():
    t0 = time.time()
    prot[gname] = read_fasta_gz(os.path.join(DATA, g["faa"]))
    rows, missing = parse_gff(os.path.join(DATA, g["gff"]), prot[gname])
    cds[gname] = rows
    tsum[gname] = dict(proteins=len(prot[gname]), residues=sum(len(s) for s in prot[gname].values()),
                       cds_rows=len(rows), cds_without_protein=missing, parse_sec=round(time.time() - t0, 2))
    with open(f"{REFS}/{gname}_cds.tsv", "w", encoding="utf-8") as fh:
        fh.write("locus_tag\tprotein_id\tgene\tproduct\tcontig\tstart\tend\tstrand\taa_len\tec\tpseudo\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in ("locus_tag","protein_id","gene","product","contig","start","end","strand","aa_len","ec","pseudo")) + "\n")

# ---------- 3. gene localisation rules ----------
RULES = {
    "scpA": dict(label="sbm/scpA methylmalonyl-CoA mutase (EC 5.4.99.2)",
                 primary=lambda r: r["gene"].lower() in {"scpa","sbm","mma","mutb"} or
                                   (re.search(r"methylmalonyl-CoA mutase", r["product"], re.I) and "family protein" not in r["product"].lower())),
    "scpB": dict(label="scpB/argK methylmalonyl-CoA decarboxylase (EC 7.2.4.3)",
                 primary=lambda r: r["gene"].lower() in {"argk","mmda"} or
                                   re.search(r"methylmalonyl-CoA decarboxylase", r["product"], re.I)),
    "scpC": dict(label="ygfH/scpC propionyl-CoA:succinate CoA transferase (EC 2.8.3.27)",
                 primary=lambda r: r["gene"].lower() in {"scpc","ygfh"} or
                                   re.search(r"propionyl-CoA:succinate", r["product"], re.I) or
                                   re.search(r"succinate CoA transferase", r["product"], re.I)),
    # pduC/D/E: the product regex is anchored on "propanediol"/"diol" so that unrelated
    # dehydratases (e.g. 3-isopropylmalate dehydratase leuC/leuD) can never match.
    "pduC": dict(label="pduC propanediol dehydratase large subunit (EC 4.2.1.28)",
                 primary=lambda r: r["gene"].lower() == "pduc" or
                                   bool(re.search(r"(propanediol|diol)[^;]{0,60}dehydratase", r["product"], re.I)
                                        and re.search(r"large subunit", r["product"], re.I))),
    "pduD": dict(label="pduD propanediol dehydratase medium subunit (EC 4.2.1.28)",
                 primary=lambda r: r["gene"].lower() == "pdud" or
                                   bool(re.search(r"(propanediol|diol)[^;]{0,60}dehydratase", r["product"], re.I)
                                        and re.search(r"medium subunit", r["product"], re.I))),
    "pduE": dict(label="pduE propanediol dehydratase small subunit (EC 4.2.1.28)",
                 primary=lambda r: r["gene"].lower() == "pdue" or
                                   bool(re.search(r"(propanediol|diol)[^;]{0,60}dehydratase", r["product"], re.I)
                                        and re.search(r"small subunit", r["product"], re.I))),
}
# secondary (looser) candidate rules -> used to grow candidate sets for scpC etc.
SECONDARY = {
    "scpA": re.compile(r"methylmalonyl-CoA mutase", re.I),
    "scpB": re.compile(r"methylmalonyl-CoA decarboxylase|methylmalonyl-CoA epimerase", re.I),
    "scpC": re.compile(r"CoA transferase|CoA-transferase|acetate CoA-transferase", re.I),
}

localisation, query_proteins = [], {}
for gname in ("YIT12067", "JCM30894", "LT2"):
    for gkey, rule in RULES.items():
        prim = [r for r in cds[gname] if rule["primary"](r) and r["protein_id"]]
        sec = []
        if gkey in SECONDARY and not prim:
            sec = [r for r in cds[gname] if SECONDARY[gkey].search(r["product"]) and r["protein_id"]]
            prim = sec
        for r in prim:
            localisation.append(dict(genome=gname, gene_key=gkey, rule="primary" if prim is not sec else "secondary",
                                     locus_tag=r["locus_tag"], protein_id=r["protein_id"], gene=r["gene"],
                                     product=r["product"], contig=r["contig"], start=r["start"], end=r["end"],
                                     strand=r["strand"], aa_len=len(prot[gname].get(r["protein_id"], "")),
                                     matching_basis=f"gene={r['gene']!r}; product={r['product']!r}",
                                     ec=r["ec"]))
        if not prim:
            localisation.append(dict(genome=gname, gene_key=gkey, rule="none", locus_tag="", protein_id="",
                                     gene="", product="", contig="", start="", end="", strand="", aa_len=0,
                                     matching_basis="no CDS matched the annotation rule", ec=""))

with open(OUTP + "/gene_localisation.tsv", "w", encoding="utf-8") as fh:
    cols = ["genome","gene_key","rule","locus_tag","protein_id","gene","product","contig","start","end","strand","aa_len","ec","matching_basis"]
    fh.write("\t".join(cols) + "\n")
    for row in localisation:
        fh.write("\t".join(str(row[c]) for c in cols) + "\n")

# ---------- 4. query FASTA sets ----------
def write_faa(path, entries, header_suffix=None):
    used = set()
    with open(path, "w", encoding="utf-8") as fh:
        for tag, acc, seq in entries:
            hdr = tag + "|" + acc
            assert hdr not in used, hdr
            used.add(hdr)
            fh.write(">" + hdr + "\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i+60] + "\n")

# scp queries: designated + secondary candidates
scp_entries, scp_meta = [], []
for row in localisation:
    if row["gene_key"] not in ("scpA","scpB","scpC"):
        continue
    if row["genome"] == "LT2":
        continue
    seq = prot[row["genome"]].get(row["protein_id"], "")
    if not seq:
        continue
    tag = f"{row['genome']}_{row['gene_key']}_{row['locus_tag']}"
    scp_entries.append((tag, row["protein_id"], seq))
    scp_meta.append(dict(tag=tag, genome=row["genome"], gene_key=row["gene_key"], locus_tag=row["locus_tag"],
                         protein_id=row["protein_id"], aa_len=len(seq), product=row["product"]))
write_faa(REFS + "/scp_queries.faa", scp_entries)
json.dump(scp_meta, open(REFS + "/scp_queries.json", "w"), indent=1)

# pduCDE queries from LT2 annotation (gene pduC/pduD/pduE)
pdu_entries, pdu_meta = [], []
for key in ("pduC","pduD","pduE"):
    rows = [r for r in cds["LT2"] if RULES[key]["primary"](r) and r["protein_id"]]
    for r in rows:
        seq = prot["LT2"].get(r["protein_id"], "")
        tag = f"LT2_{key}_{r['locus_tag']}"
        pdu_entries.append((tag, r["protein_id"], seq))
        pdu_meta.append(dict(tag=tag, gene=key, locus_tag=r["locus_tag"], protein_id=r["protein_id"],
                             contig=r["contig"], start=r["start"], end=r["end"], strand=r["strand"],
                             aa_len=len(seq), product=r["product"]))
write_faa(REFS + "/PduCDE_LT2.faa", pdu_entries)
json.dump(pdu_meta, open(REFS + "/PduCDE_LT2.json", "w"), indent=1)

# verify against the pre-extracted reference file supplied with the task data
ref_path = r"data/refs/PduCDE_Senterica_LT2.faa"
ref_check = []
if os.path.exists(ref_path):
    refs_seqs, name, chunks = {}, None, []
    for line in open(ref_path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name: refs_seqs[name] = "".join(chunks)
            name, chunks = line[1:].strip(), []
        else:
            chunks.append(line.strip())
    if name: refs_seqs[name] = "".join(chunks)
    for hdr, seq in refs_seqs.items():
        hit = [m for m in pdu_meta if m["protein_id"] in hdr]
        ref_check.append(dict(reference_header=hdr, reference_len=len(seq),
                              matched_protein=hit[0]["protein_id"] if hit else None,
                              identical=bool(hit) and prot["LT2"].get(hit[0]["protein_id"], "") == seq))

summary = dict(generated=time.strftime("%Y-%m-%dT%H:%M:%S"), proteomes=tsum,
               md5=md5_report, pdu_meta=pdu_meta, scp_meta=scp_meta,
               pdu_reference_crosscheck=ref_check,
               localisation_counts={})
for g in ("YIT12067","JCM30894","LT2"):
    summary["localisation_counts"][g] = {k: sum(1 for r in localisation if r["genome"]==g and r["gene_key"]==k and r["rule"]!="none") for k in RULES}
json.dump(summary, open(OUTP + "/01_prepare_summary.json", "w"), indent=1)

print(json.dumps(dict(md5=[(m["genome"], m["file"], m["status"]) for m in md5_report],
                      proteomes={k: (v["proteins"], v["residues"]) for k, v in tsum.items()},
                      scp_queries=[(m["tag"], m["aa_len"]) for m in scp_meta],
                      pdu_queries=[(m["tag"], m["protein_id"], m["aa_len"]) for m in pdu_meta],
                      ref_check=ref_check, loc=summary["localisation_counts"]), indent=1))
