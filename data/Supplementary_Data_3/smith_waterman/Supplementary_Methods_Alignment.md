# Supplementary Methods — Alignment

**Rebuilding Supplementary Table S2 from local RefSeq data with a self-built search pipeline**

Version 1.0 · pipeline executed 2026-12-01 · all artefacts in `sw_out/`

---

## 0. Scope and a necessary disclaimer

This document describes, precisely enough for a third party to repeat it, how the alignment
values in the rebuilt Supplementary Table S2 were produced.

**The searches reported here are not BLAST searches.** No BLAST+ executable was available in
the environment in which this work was done (the NCBI archive could not be retrieved over the
available bandwidth, and no local BLAST installation existed), so a two-stage workflow was
implemented from scratch on top of Biopython 1.88:

1. a **k-mer prefilter** over the complete target proteome, and
2. **local pairwise alignment** of the surviving candidates with `Bio.Align.PairwiseAligner`.

The E-values in the table are **Karlin–Altschul estimates computed from the same scoring
parameters**, not values printed by BLAST. Every place in the documents where such a number
appears, it is labelled an estimate. The workflow was validated with (i) self-searches that must
return the query exactly, and (ii) a genuine low-identity cross-species homologue that must be
found (Section 8).

---

## 1. Software and environment

| Item | Value |
|---|---|
| Operating system | Windows, 64-bit |
| Python | 3.12.14 |
| Biopython | 1.88 (`Bio.Align.PairwiseAligner`, `Bio.Align.substitution_matrices`) |
| python-docx | present (table rendering) |
| NumPy | present (not required by the pipeline) |
| Interpretation | CPython 3.12.14 |

The pipeline uses only the standard library plus Biopython for the alignment stage and
python-docx for the Word output. It contains no shell calls and no external binaries.

---

## 2. Data sources

All genome files are RefSeq (NCBI) FTP artefacts. Retrieval date: **2026-12-01**.
Integrity: every file below was checked against the official `*_md5checksums.txt` published
alongside it on the NCBI FTP server; **all nine files matched** (record:
`outputs/01_prepare_summary.json` → key `md5`, status `MATCH`).

### 2.1 *Phascolarctobacterium succinatutens* YIT 12067 — type strain

| Field | Value |
|---|---|
| Assembly accession | **GCF_000188175.1** |
| Assembly name | ASM18817v1 |
| Files used | `GCF_000188175.1_ASM18817v1_protein.faa.gz` (412 226 B, md5 `a41082db92d45dec9a4b37828d505f9f`) · `GCF_000188175.1_ASM18817v1_genomic.gff.gz` (197 443 B, md5 `a75edf515aec4bacb289aa2d1e9b8857`) · `GCF_000188175.1_ASM18817v1_genomic.fna.gz` (633 950 B, md5 `25c3f87eb5cf044c0616d5d37c82942b`) |
| Proteins / residues | 1 983 / 612 617 |
| CDS rows in GFF3 | 2 024 (every CDS carries a `protein_id` present in the protein FASTA: 0 without) |

### 2.2 *Phascolarctobacterium faecium* JCM 30894 — human-derived isolate, not the type strain

| Field | Value |
|---|---|
| Assembly accession | **GCF_003945365.1** |
| Assembly name | PFJ30894_01 |
| Files used | `GCF_003945365.1_PFJ30894_01_protein.faa.gz` (485 837 B, md5 `bf66e63c2b7329ee7b644c7f8a2e7938`) · `GCF_003945365.1_PFJ30894_01_genomic.gff.gz` (225 404 B, md5 `3422148781eac49d51933d65bd632f61`) · `GCF_003945365.1_PFJ30894_01_genomic.fna.gz` (724 891 B, md5 `1870fccebde7747dc56d8766288b087a`) |
| Proteins / residues | 2 288 / 727 266 |
| CDS rows in GFF3 | 2 300 (0 without a protein accession) |

### 2.3 *Salmonella enterica* subsp. *enterica* serovar Typhimurium str. LT2 — positive control

| Field | Value |
|---|---|
| Assembly accession | **GCF_000006945.2** |
| Assembly name | ASM694v2 |
| Files used | `GCF_000006945.2_ASM694v2_protein.faa.gz` (952 629 B, md5 `13f653819de253a1ce5e3c4436ce93ca`) · `GCF_000006945.2_ASM694v2_genomic.gff.gz` (549 128 B, md5 `47d486b499263e351595a35a90e90318`) |
| Proteins / residues | 4 554 / 1 427 167 |
| CDS rows in GFF3 | 4 555 |

### 2.4 Residue sanitisation

Three residues in the LT2 proteome fall outside the BLOSUM62 alphabet (U, O, J or a stop
character); they were replaced by `X` before indexing and alignment so that the substitution
matrix can be applied. No residue was masked in the two *Phascolarctobacterium* proteomes.
Count recorded in `outputs/02_search_summary.json` → `nonstandard_residues`.

---

## 3. Query sets

### 3.1 scp genes (sbm/scpA, scpB, scpC)

The three genes were located in each assembly **from the GFF3 annotation**, using the rules in
Section 6, and their protein sequences were taken from the matching RefSeq protein FASTA by
`protein_id`. Result (`outputs/gene_localisation.tsv`):

| Genome | Gene | Locus tag | Protein | Length | Coordinates | Matching basis |
|---|---|---|---|---|---|---|
| YIT 12067 | sbm/scpA | HMPREF9443_RS02025 | WP_009144832.1 | 731 aa | NZ_GL830857.1:42 746–44 941 (−) | `gene=scpA`; product “methylmalonyl-CoA mutase” |
| YIT 12067 | scpB/argK | HMPREF9443_RS06035 | WP_009145658.1 | 499 aa | NZ_GL830888.1:68 159–69 658 (+) | `gene=mmdA`; product “methylmalonyl-CoA decarboxylase subunit alpha” |
| YIT 12067 | scpC/ygfH | HMPREF9443_RS06010 | WP_009145653.1 | 512 aa | NZ_GL830888.1:62 634–64 172 (+) | product “succinate CoA transferase” (no gene symbol in this assembly) |
| JCM 30894 | sbm/scpA | PFJ30894_RS04260 | WP_125669126.1 | 728 aa | NZ_AP019004.1:872 186–874 372 (+) | `gene=scpA`; product “methylmalonyl-CoA mutase” |
| JCM 30894 | scpB/argK | PFJ30894_RS04435 | WP_044491883.1 | 499 aa | NZ_AP019004.1:914 403–915 902 (+) | `gene=mmdA`; product “methylmalonyl-CoA decarboxylase subunit alpha” |
| JCM 30894 | scpB/argK (2nd copy) | PFJ30894_RS04455 | WP_044491883.1 | 499 aa | NZ_AP019004.1:918 486–919 985 (+) | same product; **shares one RefSeq protein accession with RS04435** |
| JCM 30894 | scpC/ygfH | PFJ30894_RS04410 | WP_021718261.1 | 506 aa | NZ_AP019004.1:908 947–910 467 (+) | product “acetyl-CoA hydrolase/transferase family protein”; assigned as the orthologue of HMPREF9443_RS06010 by reciprocal best hit (Section 7) |

### 3.2 pduCDE

`pduC`, `pduD` and `pduE` were extracted from the **LT2** assembly by `gene=pduC/pduD/pduE`
(product text “propanediol utilization dehydratase, large/medium/small subunit”):

| Gene | Locus tag | Protein | Length | Coordinates |
|---|---|---|---|---|
| pduC | STM2040 | NP_460985.1 | 554 aa | NC_003197.2:2 117 955–2 119 619 (+) |
| pduD | STM2041 | NP_460986.1 | 224 aa | NC_003197.2:2 119 630–2 120 304 (+) |
| pduE | STM2042 | NP_460987.1 | 173 aa | NC_003197.2:2 120 319–2 120 840 (+) |

These three sequences were compared byte-for-byte with the separately supplied reference file
`refs/PduCDE_Senterica_LT2.faa`; all three are identical (record:
`outputs/01_prepare_summary.json` → `pdu_reference_crosscheck`, `identical: true`).

The extraction itself is re-run from the RefSeq files by `scripts/01_prepare.py`, so the query
FASTA (`refs/PduCDE_LT2.faa`, `refs/scp_queries.faa`) is regenerated rather than trusted.

---

## 4. Algorithm

### 4.1 Stage 1 — k-mer prefilter

**k = 4.** For each target proteome an inverted index is built: every distinct 4-mer of every
protein → the list of proteins containing it. For a query, the number of **distinct query 4-mers
that also occur in the target** is counted for every target protein, and the **top N = 50**
targets are carried forward (ranking: seed count descending, then target length descending, then
accession).

What "seed count" means: it is a set intersection, so a 4-mer occurring ten times in a target
contributes 1. Query 4-mers containing `X` (or `U`) are skipped in both index and query.

**Why k = 4 rather than 5.** 20⁴ = 160 000 possible 4-mers versus 20⁵ = 3.2 × 10⁶ possible
5-mers, so a single 4-mer lookup returns on average
N_residues / 160 000 ≈ 3.8 accidental index entries in YIT 12067, 4.5 in JCM 30894 and 8.9 in
LT2 — small against the thousands of k-mers that a real homologue shares, so specificity is
already adequate at k = 4. A 5-mer requires at least ~6–7 consecutive identical residues between
query and target; for the short queries used here (PduD, 224 aa; PduE, 173 aa) and for homologues
in the 30–50 % identity range that requirement starts to remove genuine seeds. The empirical
check below shows that k = 4 and k = 5 return the same best hit whenever a genuine homologue
exists, while k = 4 keeps more headroom for the short/divergent queries. k = 4 was therefore used
for every result reported.

Observed seed counts (from the archived candidate tables) show the separation the prefilter
achieves: a 100 %-identical self-hit carries 550 shared 4-mers; a genuine 45 %-identity
cross-species homologue (pduL) carries 12; the 50 highest-seed proteins of a query that has *no*
homologue in that proteome carry 4–20 (median 5–10). The last observation is also the reason the
prefilter is not trusted for negative results — see Section 8.3.

### 4.2 Stage 2 — local pairwise refinement

Each of the (at most) 50 candidates is aligned to the query with

```python
from Bio import Align
from Bio.Align import substitution_matrices
al = Align.PairwiseAligner()
al.mode = "local"
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score   = -11
al.extend_gap_score = -1
alignment = al.align(query, target)[0]      # highest-scoring local alignment
```

In Biopython a gap of length n scores `open + (n − 1) · extend`, i.e. the scoring system is
BLOSUM62 with gap costs 11/1 — the BLASTP default. The highest-scoring local alignment only is
reported (one HSP per query–target pair); sub-optimal HSPs were not enumerated.

### 4.3 Metrics

Derived from the aligned rows of the `Alignment` object (row 0 = query with gaps, row 1 = target
with gaps):

| Quantity | Definition used here |
|---|---|
| Alignment length (aa) | number of columns of the local alignment |
| Identity (%) | 100 × (columns where the two residues are identical and neither is a gap) / alignment length |
| Query coverage (%) | 100 × (number of query residues that fall inside the alignment) / query length |
| Raw score S | `alignment.score` (BLOSUM62 + gap costs, as configured) |
| Bit score | (λ · S − ln K) / ln 2 |

Note on the identity definition: gaps count in the denominator (identical columns / all aligned
columns), which is the stricter convention and is why a value here can differ by a few tenths of
a percent from a BLAST report's `% identity` (identities / alignment length excluding gap
columns). The definition is stated with the table so the numbers cannot be mistaken for BLAST
output.

### 4.4 E-value — an estimate, and how it is computed

```
E = K · m · n · exp(−λ · S_raw)
```

| Symbol | Value / meaning |
|---|---|
| λ | **0.267** |
| K | **0.041** |
| m | query length in residues |
| n | total residues of the searched proteome (YIT 12067: 612 617; JCM 30894: 727 266; LT2: 1 427 167) |
| S_raw | raw local-alignment score from PairwiseAligner (BLOSUM62, gap open −11, extend −1) |

**Where λ and K come from.** These are the Karlin–Altschul statistical parameters tabulated by
NCBI for the BLOSUM62 matrix with gap open 11 / gap extend 1 (the BLASTP default scoring system):
λ = 0.267, K = 0.041 (H ≈ 0.14). The underlying theory is Karlin & Altschul (1990, *PNAS*
87:2264–2268) and Altschul et al. (1997, *Nucleic Acids Research* 25:3389–3402); the parameter
values are the ones published in the BLAST substitution-matrix/statistics tables for that matrix
and gap-cost combination.

**What this estimate is not.** It assumes (i) that the gapped local score of this implementation
follows the same extreme-value distribution as BLAST's gapped alignment with the same scoring
system, and (ii) that the effective search space is m·n. Neither assumption was verified here by
simulation. The estimate is therefore indicative: it is used to *rank and threshold*, never as a
statement about a BLAST run, and the table labels the column “E-value (estimated)”. Values below
the double-precision floor are printed as `0.0`; the smallest non-zero value printed in the
table is 2.96 × 10⁻⁹⁴.

---

## 5. Decision thresholds

Identical to the thresholds used in the previous table:

| Criterion | Threshold |
|---|---|
| E-value | < 1 × 10⁻⁵ (estimated) |
| Identity | ≥ 30 % |
| Query coverage | ≥ 70 % |

A gene is called **present** only when all three hold. When they do not, the table reports the
**best value actually obtained anywhere in that proteome** — accession, coordinates, identity,
coverage, bit score and E-value — instead of the phrase “no hit”.

---

## 6. Gene-localisation rules (and two annotation traps that were excluded)

Rules are implemented in `scripts/01_prepare.py`; matches are logged with their basis in
`outputs/gene_localisation.tsv`.

| Gene key | Rule |
|---|---|
| sbm/scpA | `gene` ∈ {scpA, sbm, mma, mutB} **or** product contains “methylmalonyl-CoA mutase” and not “family protein” |
| scpB/argK | `gene` ∈ {argk, mmda} **or** product contains “methylmalonyl-CoA decarboxylase” |
| scpC/ygfH | `gene` ∈ {scpc, ygfh} **or** product contains “propionyl-CoA:succinate” or “succinate CoA transferase” |
| pduC / pduD / pduE | `gene` = pduC/pduD/pduE **or** product contains (“propanediol” or “diol”) *and* “dehydratase” within 60 characters *and* the matching subunit word |

Two traps were found and deliberately excluded:

* **SMC-Scp complex subunit ScpB.** Both assemblies contain a gene whose symbol is literally
  `scpB` (YIT 12067: HMPREF9443_RS06575, WP_009145777.1, 192 aa; JCM 30894: PFJ30894_RS08055,
  WP_021718468.1, 199 aa). It is the chromosome-segregation protein ScpB, unrelated to
  methylmalonyl-CoA decarboxylase; the rule requires the product text, not the symbol alone.
* **3-isopropylmalate dehydratase (leuC/leuD).** A naive “dehydratase … large subunit” pattern
  matches leuC and leuD in both genomes (YIT 12067: WP_009145338.1; JCM 30894: WP_125669178.1,
  WP_125669337.1). The pdu rule is therefore anchored on “propanediol”/“diol”, which excludes
  them.

---

## 7. Orthologue assignment (reciprocal best hit)

1. The three scp genes were located in each assembly by the rules above.
2. Each located protein was searched against the **complete** partner proteome (prefilter over
   all 1 983 / 2 288 proteins, top 50 refined).
3. A pair is a **reciprocal best hit** when each protein is the other's highest-scoring hit
   (raw score, not E-value) in the partner proteome.
4. For scpC the annotation is not sufficient — YIT 12067 and JCM 30894 both carry a gene whose
   product is exactly “succinate CoA transferase”, but those two genes are *paralogues*
   (49.7 % identity over 497 columns), each with its own, better-conserved orthologue
   (81.2 % identity, 506 columns). The table therefore reports the reciprocal-best-hit pair
   (HMPREF9443_RS06010 ↔ PFJ30894_RS04410) and documents the trap as control 4/control 5.
   Synteny corroborates the assignment: RS06010 sits in the same gene order
   (CoA transferase → acyl-CoA mutase → B12-binding → meaB → epimerase → decarboxylase) as
   RS04410 (NuoF, FeFe-hydrogenase, transferase, mutase, B12, meaB, epimerase, mmdA).

---

## 8. Controls

### 8.1 Positive control — LT2 self-search

Each pduCDE query was searched against the LT2 proteome with the identical pipeline. The query
was recovered exactly in every case, which shows that both stages reach the correct target and
that the metric code reports identity 100 % / coverage 100 % when it should:

| Query | Hit | Identity | Coverage | Alignment | Bit score | E (estimate) |
|---|---|---|---|---|---|---|
| PduC (NP_460985.1) | NP_460985.1 | 100.0 % | 100.0 % | 554 aa | 1 098.6 | 0.0 |
| PduD (NP_460986.1) | NP_460986.1 | 100.0 % | 100.0 % | 224 aa | 436.0 | 1.76 × 10⁻¹²³ |
| PduE (NP_460987.1) | NP_460987.1 | 100.0 % | 100.0 % | 173 aa | 338.6 | 2.96 × 10⁻⁹⁴ |

### 8.2 Sensitivity control — a genuine low-identity cross-species homologue

Both *Phascolarctobacterium* genomes retain a `pduL` (phosphate propanoyltransferase) gene.
Using it as a query shows the pipeline finds real homologues at the identity level the negative
result has to exclude:

| Query | Target | Hit | Identity | Coverage | E (estimate) |
|---|---|---|---|---|---|
| YIT 12067 pduL (WP_021720810.1) | LT2 | NP_460992.1 (STM2047) | 45.2 % | 91.6 % | 5.66 × 10⁻³⁸ |
| LT2 pduL (NP_460992.1) | YIT 12067 | WP_021720810.1 | 45.2 % | 83.8 % | 2.67 × 10⁻³⁸ |
| LT2 pduL (NP_460992.1) | JCM 30894 | WP_046430500.1 | 46.2 % | 86.2 % | 3.75 × 10⁻³⁹ |

### 8.3 Prefilter-free control for every negative result

Because a k-mer prefilter can in principle discard a remote homologue before it is scored, every
pduCDE query was **also** aligned against **every** protein of YIT 12067 (1 983) and JCM 30894
(2 288) with the prefilter switched off — 3 × (1 983 + 2 288) = 12 813 complete local alignments
(`outputs/exhaustive/`). The best value in the complete scan is the one tabulated for each
negative row. The control also shows the prefilter is not *needed* for these negatives: no
protein in either proteome reaches even 40 % identity / 70 % coverage against PduC, PduD or PduE.

### 8.4 k and N sensitivity

Four query/target combinations were re-run with k = 4/N = 50, k = 5/N = 50 and k = 4/N = 200
(`outputs/02_search_summary.json` → `sensitivity`):

* scpC (YIT 12067) vs JCM 30894 and PduC vs LT2: the best hit is the same accession under all
  three configurations (identical best hit, identical number of hits passing the thresholds).
* PduC vs YIT 12067 and PduE vs JCM 30894 (queries with no homologue): the *top-ranked noise*
  differs between configurations, as expected when there is no signal to rank; none of the
  configurations produced a hit passing the thresholds. This is precisely why Section 8.3 is
  the authoritative control for the negatives.

---

## 9. Files, commands and run time

### 9.1 Layout

```
tables2b/
  scripts/01_prepare.py      md5 verification, GFF3 parsing, gene localisation, query FASTA
  scripts/ksearch.py         the search engine (index, prefilter, refinement, metrics, E-value)
  scripts/02_search.py       designated scp searches, pduCDE searches, controls, k/N sensitivity
  scripts/02b_extra.py       reciprocal/paralogue searches, CoA-transferase candidate matrix, pduL controls
  scripts/03_table.py        assembles Table_S2_new.tsv from the recorded outputs
  scripts/04_docx.py         renders Table_S2_new.docx
  refs/                      regenerated CDS tables and query FASTA files
  outputs/                   every candidate table, every prefilter-free scan, summaries
  Table_S2_new.tsv           machine-readable table (with source_row per row)
  Table_S2_new.docx          the supplementary table
  Supplementary_Methods_Alignment.md   this document
  REPORT.md                  comparison with the previous table, anomalies
```

### 9.2 Commands

```bat
set PYTHONIOENCODING=utf-8
set PY=<path to python.exe>
cd /d %SW_OUT%

%PY% scripts\01_prepare.py     ::  integrity + annotation + query sets
%PY% scripts\02_search.py      ::  main searches, controls, sensitivity
%PY% scripts\02b_extra.py      ::  reciprocal/paralogue checks, pduL controls, matrix
%PY% scripts\03_table.py       ::  Table_S2_new.tsv
%PY% scripts\04_docx.py        ::  Table_S2_new.docx
```

`scripts/run_all.py` runs the five steps in order. The scripts are deterministic: index
construction, ranking (with explicit tie-breaks) and alignment are all reproducible, so a re-run
reproduces the numbers below bit for bit.

### 9.3 Run time (measured, single machine)

| Step | Wall time |
|---|---|
| `01_prepare.py` (9 files hashed, 3 GFF3 parsed, 6 879 CDS rows, 5 query FASTA written) | 0.4 s |
| `02_search.py` (16 prefiltered searches × 50 alignments, 6 prefilter-free scans = 12 813 alignments, 12 sensitivity searches) | 71.9 s |
| `02b_extra.py` (8 further searches + 10-protein all-vs-all matrix) | 12.0 s |
| `03_table.py` (TSV assembly) | 0.5 s |
| `04_docx.py` (Word rendering + layout self-check) | 0.7 s |
| **Whole pipeline, cold start (`scripts/run_all.py`)** | **85.4 s** |

Inside `02_search.py`: building the two indices per proteome takes 6.2 s, the 16 prefiltered
searches ≈ 11 s, the six prefilter-free scans ≈ 49 s (they dominate, as they must — they align
every protein) and the sensitivity re-runs ≈ 6 s.

---

## 10. Limitations, stated where they matter

1. **The searches are not BLAST.** No BLAST database, no BLAST E-value, no BLAST statistics.
   The prefilter is a seed-count heuristic and the refinement is a single best local alignment
   per pair; suboptimal HSPs are not enumerated, so a gene present as two separate conserved
   fragments is scored as one local alignment.
2. **A k-mer prefilter can miss remote homologues.** With k = 4 a homologue must share at least
   one 4-mer, which is almost always true above ~30 % identity but not guaranteed below it. The
   control in Section 8.3 (complete prefilter-free scan for every negative) removes this risk
   from the pduCDE conclusions; for the scp conclusions the hits are strong positives, which a
   prefilter cannot hide.
3. **λ and K are borrowed, not calibrated.** They are NCBI's published values for BLOSUM62 with
   gap costs 11/1; the estimate assumes this implementation's gapped score distribution is
   comparable. E-values are adequate for thresholds far from the boundary (all reported hits are
   either < 10⁻³⁷ or > 10⁻¹) but should not be quoted as BLAST-equivalent.
4. **Identity convention differs from BLAST's** (gap columns are counted in the denominator).
   Differences of a few tenths of a percent against a BLAST report are expected.
5. **Annotation is evidence, not truth.** Two independent traps were found (Section 6), and one
   gene pair with identical annotation turned out to be paralogous (Section 7). Gene assignment
   here rests on sequence (reciprocal best hit) plus synteny, not on annotation text.
6. **Paralogous copies are reported, not resolved.** JCM 30894 carries two identical copies of
   scpB that share one RefSeq protein accession; a table cell cannot distinguish them and both
   locus tags are given.

---

## 11. Reproduction checklist

1. Download the three assemblies (protein FASTA + GFF3) listed in Section 2 from the NCBI RefSeq
   FTP, date 2026-12-01, and verify the md5 values in the table.
2. Run the five commands of Section 9.2.
3. Compare `outputs/gene_localisation.tsv` (20 rows) and `Table_S2_new.tsv` (20 rows) with the
   copies in this directory; they should be identical.
4. Spot-check any number against the file and line named in the `source_row` column of
   `Table_S2_new.tsv`.
