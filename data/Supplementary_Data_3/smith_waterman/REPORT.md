# REPORT — rebuilding Supplementary Table S2 from local RefSeq data

Date: 2026-12-01 · output directory `sw_out/`
Method: self-built k-mer prefilter + `Bio.Align.PairwiseAligner` refinement (see
`Supplementary_Methods_Alignment.md`). **Not BLAST.** The project directory
(`C:\Users\Administrator\Desktop\项目一\`) was only read, never written.

---

## 1. What was asked, and what the data turned out to be

The previous table listed four gene groups and ascribed them to specific locus tags, protein
accessions and identity values. Two things had to be separated before any number could be
compared: whether the **identifiers exist**, and whether the **values** are reproducible.

| | Previous table | This rebuild |
|---|---|---|
| scpA / scpB / scpC identifiers | 6 locus tags, 6 protein accessions | **none of the 12 identifiers belongs to the gene claimed** (Section 2.1) |
| scpA / scpB / scpC identity | 100 %, 100 %, 100 % | **75.5 %, 96.0 %, 81.2 %** |
| pduCDE in YIT 12067 | Absent, "no hit by tblastn" | **Absent — confirmed, with numbers** (best E 0.14–0.62) |
| pduCDE in JCM 30894 | Present, RS10790–RS10810 | **Not supported: no pduC/D/E gene exists in that assembly** (Section 2.4) |

The headline of this rebuild is therefore not a cosmetic recalculation: three of the four rows
change value, and the fourth changes verdict.

---

## 2. Item-by-item comparison (old value → measured value)

### 2.1 Identifiers that do not belong to the claimed genes

All six old locus tags fall into this class, so they are treated as one group.

| Claimed | Actual in the assembly | Evidence |
|---|---|---|
| `HMPREF9444_RS0115295`, `…_115300`, `…_115305` (YIT 12067) | The assembly contains **no** tag with the prefix `HMPREF9444`; all 4 206 YIT 12067 tags are `HMPREF9443_*` with five-digit numbering | `grep` over the GFF3: `HMPREF9444` → 0 matches, `HMPREF9443` → 4 206 matches |
| `WP_014081070.1`, `WP_014081071.1`, `WP_014081072.1` (YIT 12067 "protein IDs") | Not present in the YIT 12067 protein FASTA | `01_prepare.py` accession set test, all three `ABSENT` |
| `PFJ30894_RS07470`, `…_RS07480`, `…_RS07485` (JCM 30894) with `WP_021717884.1`, `WP_021717886.1`, `WP_021717887.1` | The three locus tags exist but annotate **type IV pilus inner membrane component PilO**, **efflux RND transporter permease subunit** and **nickel pincer cofactor biosynthesis protein LarB**; of the three protein IDs only `WP_021717884.1` exists, and it is a **hypothetical protein** at `PFJ30894_RS11765`, 1.38 Mb away from RS07470 | GFF3 attribute dump of all 2 300 JCM CDS; protein FASTA key test |
| `PFJ30894_RS10790–RS10810` as pduC/pduD/pduE, with `WP_021719897.1–WP_021719899.1` | RS10790 = **FAD-dependent oxidoreductase**, RS10800 = **hypothetical protein**, RS10810 = **4Fe-4S binding protein**; the three cited protein IDs are **absent** from the JCM proteome; the assembly contains only one pdu-family gene symbol, `pduL` | GFF3 dump of the region 2 239 707–2 244 588; gene-symbol census (`gene=pdu[A-Z]` → `{pduL}` only, in both genomes) |

### 2.2 Row S2A-1 — sbm / scpA (methylmalonyl-CoA mutase, EC 5.4.99.2)

| Field | Old value | Measured value |
|---|---|---|
| YIT 12067 locus / protein | `HMPREF9444_RS0115295` / `WP_014081070.1` | `HMPREF9443_RS02025` / `WP_009144832.1` (731 aa, NZ_GL830857.1:42 746–44 941, −) |
| JCM 30894 locus / protein | `PFJ30894_RS07470` / `WP_021717884.1` | `PFJ30894_RS04260` / `WP_125669126.1` (728 aa, NZ_AP019004.1:872 186–874 372, +) |
| Identity | 100 % (coverage 99 %) | **75.5 %**, alignment 723 aa, coverage 98.5 % (YIT→JCM) / 99.2 % (JCM→YIT) |
| Bit score / E (estimate) | E "0.0" | bit 1 107.0, E = 0.0 (below the double-precision floor) |
| Reciprocal best hit | "Bidirectional best hit" | **Confirmed**: each protein is the other's top-scoring hit in the partner proteome |

### 2.3 Row S2A-2, S2A-3 — scpB / argK and scpC / ygfH

| Field | Old value | Measured value |
|---|---|---|
| scpB YIT locus / protein | `HMPREF9444_RS0115300` / `WP_014081071.1` | `HMPREF9443_RS06035` (`mmdA`) / `WP_009145658.1` (499 aa, NZ_GL830888.1:68 159–69 658, +) |
| scpB JCM locus / protein | `PFJ30894_RS07480` / `WP_021717886.1` | `PFJ30894_RS04435` **and** `PFJ30894_RS04455` / `WP_044491883.1` (499 aa each) |
| scpB identity | "100 % vs. *P. faecium* (100 % coverage)" — flagged in the old note (4) as needing verification | **96.0 %**, alignment 499 aa, coverage 100.0 % both directions, bit 961.4, E = 1.37 × 10⁻²⁸¹ / 1.15 × 10⁻²⁸¹ |
| scpC YIT locus / protein | `HMPREF9444_RS0115305` / `WP_014081072.1` | `HMPREF9443_RS06010` / `WP_009145653.1` (512 aa, NZ_GL830888.1:62 634–64 172, +) |
| scpC JCM locus / protein | `PFJ30894_RS07485` / `WP_021717887.1` | `PFJ30894_RS04410` / `WP_021718261.1` (506 aa, NZ_AP019004.1:908 947–910 467, +) |
| scpC identity | 100 % (coverage 100 %) | **81.2 %**, alignment 506 aa, coverage 98.8 % / 99.8 %, bit 843.6, E = 4.27 × 10⁻²⁴⁶ / 3.55 × 10⁻²⁴⁶ |
| RBH | "Bidirectional best hit" (all three) | **Confirmed for all three** (forward and reverse searches run; see `Table_S2_new.tsv` rows A1–A6) |

### 2.4 Row S2B — pduCDE (propanediol dehydratase, EC 4.2.1.28)

| Field | Old value | Measured value |
|---|---|---|
| YIT 12067 | "Absent — No hit by tblastn (E 1e-10). Consistent with asaccharolytic phenotype" | **Absent, quantified.** Best values anywhere in the proteome (prefilter-free scan): PduC → `WP_230197136.1` (BamA/OMP85 outer membrane protein, NZ_GL830863.1:75 665–77 560) 37.3 % identity, 12.1 % coverage, E = 0.139; PduD → `WP_009145685.1` (IS256 transposase) 26.7 %, 63.4 %, E = 0.621; PduE → `WP_009146054.1` (homocysteine S-methyltransferase family) 23.4 %, 65.9 %, E = 0.165 |
| JCM 30894 | "Present — Locus tags PFJ30894_RS10790–RS10810 (pduC, pduD, pduE); protein IDs WP_021719897.1–WP_021719899.1" | **Not supported.** No `pduC`/`pduD`/`pduE` gene exists in the annotation; the cited protein IDs are absent from the proteome; the cited locus tags annotate unrelated proteins. Search: PduC → `WP_113077142.1` (pyruvate kinase) 22.8 %, 30.0 %, E = 0.074; PduD → `WP_125669519.1` (HydF GTPase) 29.5 %, 19.6 %, E = 0.737; PduE → `WP_125669190.1` (FAD-dependent oxidoreductase) 25.4 %, 65.9 %, E = 0.436. **No hit passes the thresholds.** |
| Positive control | (none reported) | Query recovered exactly: PduC → `NP_460985.1` NC_003197.2:2 117 955–2 119 619, 100 % / 100 %, E = 0.0; PduD → `NP_460986.1` 2 119 630–2 120 304, 100 % / 100 %, E = 1.76 × 10⁻¹²³; PduE → `NP_460987.1` 2 120 319–2 120 840, 100 % / 100 %, E = 2.96 × 10⁻⁹⁴ |

### 2.5 Semantics that changed with the method

* The old "E-value: 0.0" was presented as a BLAST output. Here E is an explicit
  Karlin–Altschul **estimate** from the same scoring parameters (λ = 0.267, K = 0.041); `0.0`
  means "below the double-precision floor", not "a measured zero".
* Identity here is identical columns / all aligned columns (gaps in the denominator), which is
  one to two tenths of a percent stricter than a BLAST `% identity`. The old table's 75.3 %
  figure from the archived BLAST run (Section 5) versus 75.5 % here is entirely this convention.

---

## 3. Findings that were not in the old table

1. **The scpC annotation is a trap.** Both assemblies contain one gene whose product text is
   exactly "succinate CoA transferase" — YIT 12067 `HMPREF9443_RS06010` and JCM 30894
   `PFJ30894_RS03730` — and they are **paralogues, not orthologues**: 49.7 % identity over 497
   columns (bit 466.1, E = 1.85 × 10⁻¹³²). Pairing by annotation text alone would have produced
   a plausible-looking but wrong pair. The reciprocal best hits are
   `HMPREF9443_RS06010` ↔ `PFJ30894_RS04410` (81.2 %, 506 columns); `PFJ30894_RS03730`'s own
   orthologue is `HMPREF9443_RS06120` (77.7 %, but only 60.1 % coverage because the YIT protein
   is 312 aa against 499 aa). Documented as controls 4 and 5 in the table.
2. **The scp cluster is syntenic and contains a second mutase.** YIT 12067
   RS06010→RS06035 and JCM 30894 RS04410→RS04435 have the same gene order
   (CoA transferase · acyl-CoA mutase large subunit · B12-binding · meaB · epimerase ·
   decarboxylase). That in-cluster mutase pair is far more conserved (93.4 %, 549 columns) than
   the two genes actually annotated `scpA` (75.5 %). Both genomes therefore carry three
   mutase-family genes, and "the" methylmalonyl-CoA mutase has to be named, not assumed.
3. **scpB is duplicated in JCM 30894** (`PFJ30894_RS04435`, `PFJ30894_RS04455`), and RefSeq
   gives both copies a single protein accession, `WP_044491883.1`. A third, more distant copy
   exists at `PFJ30894_RS01595` (88.0 % identity to the YIT protein, 499 columns). No copy
   count can be read out of a protein accession.
4. **Both genomes retain a pdu-locus remnant.** YIT 12067 `HMPREF9443_RS00975` and JCM 30894
   `PFJ30894_RS08210` are annotated phosphate propanoyltransferase (`pduL`) and are
   unambiguously homologous to LT2 PduL (45–46 % identity, E ≈ 10⁻³⁸). The negative pduCDE
   result is therefore "pduL kept, pduCDE lost", not "no pdu locus at all" — a more precise and
   more defensible statement than the old "consistent with asaccharolytic phenotype".

---

## 4. Anomalies and caveats

| # | Issue | Handling |
|---|---|---|
| 1 | `data/GCF_000006945.2_ASM694v2_genomic.gff.gz` was described in the brief as 0 bytes | The file present on disk is 549 128 B and its md5 (`47d486b499263e351595a35a90e90318`) matches the official checksum, so it was used as-is; no re-download was needed. Verified by `scripts/01_prepare.py`. |
| 2 | Three LT2 residues are outside the BLOSUM62 alphabet | Replaced by `X`; incidence recorded in `outputs/02_search_summary.json`. No residue was altered in the two *Phascolarctobacterium* proteomes. |
| 3 | The k-mer prefilter can, in principle, discard a remote homologue before scoring | Every negative was re-run with the prefilter disabled over the complete proteome (12 813 alignments, `outputs/exhaustive/`); the values tabulated for negatives come from that complete scan, not from the top-50 list. |
| 4 | For queries with no homologue, the *top-ranked* noise changes with k and N | Reported as the k/N sensitivity table; it affects only which irrelevant protein sits at rank 1 among noise, never whether a hit passes the thresholds. |
| 5 | E-values are estimates, not BLAST output | Stated in the table note, in the methods document, and in the column heading ("E-value (estimated)"). |
| 6 | Gene localisation initially picked up two false positives | `SMC-Scp complex subunit ScpB` (a chromosome-segregation protein that shares the symbol `scpB`) and `3-isopropylmalate dehydratase leuC/leuD` (matched a naive "dehydratase … subunit" pattern). Both excluded by tightening the rules; the exclusion is documented in the methods (Section 6). |
| 7 | The old table's own note (4) said the 100 % scpB identity "requires verification" | It does not hold: 96.0 % over 499 columns. |
| 8 | The archived directory `tables2/` contains a BLAST-based table and `blast_outputs/` | Not used as input, and not verifiable from this session (no BLAST executable was available here). Its scp values (75.3 %, 96.0 %, 81.2 %) agree with the independent numbers here to within the identity convention — see Section 5. |

---

## 5. Cross-check against the archived BLAST-based run (not used as input)

`Table_S2_new.tsv` in the previous working directory — produced before this rebuild and depending on
a BLAST+ installation whose provenance cannot be confirmed now — lists, for the same three gene
pairs, identity values of **75.3 %, 96.0 %, 81.2 %** (alignment 726, 499, 506 aa) against
**75.5 %, 96.0 %, 81.2 %** (alignment 723, 499, 506 aa) measured here by an independent method.
The agreement is a useful sanity check on the alignment stage. The pduCDE negatives do **not**
have to agree, and do not (that run reported best E = 0.59 / 11 / 0.59 for YIT 12067 under a
different search space); the values in this rebuild come from complete prefilter-free scans of
the proteomes and supersede them.

---

## 6. Where each number can be checked

* `Table_S2_new.tsv` column `source_row` names the file and line for **every** row, e.g.
  `outputs/candidates/YIT12067_scpA_HMPREF9443_RS02025__vs__JCM30894__k4_top50.tsv:2`.
* `outputs/candidates/` — 34 candidate tables: the top-50 prefiltered results of the 16 main and 8 supplementary searches, plus the k = 5 / N = 200 sensitivity re-runs.
* `outputs/exhaustive/` — prefilter-free scans of YIT 12067 and JCM 30894 for PduC, PduD, PduE.
* `outputs/gene_localisation.tsv` — every gene call with its annotation basis and coordinates.
* `outputs/coa_transferase_best_pairs.tsv` — best partner of every CoA-transferase-annotated
  CDS in both genomes (the scpC paralogue/orthologue distinction).
* `outputs/02_search_summary.json`, `outputs/02b_extra_summary.json` — parameters, per-query
  timings, db sizes, k/N sensitivity.
* `outputs/01_prepare_summary.json` — md5 verification of all nine files, proteome sizes,
  query cross-check against the supplied reference FASTA.

## 7. What still cannot be claimed

The rebuild supports statements about **sequence-level presence, orthology and divergence**.
It does not support any claim about enzyme activity, expression, or the phenotypic inference
("asaccharolytic") the old table attached to the negative pduCDE result; that inference was not
tested here and is left to the manuscript's own argument.
