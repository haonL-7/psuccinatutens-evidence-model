# outputs/ — raw search and alignment records

Everything in this directory was written by `scripts/01_prepare.py`, `scripts/02_search.py`,
`scripts/02b_extra.py` and `scripts/03_table.py`. Nothing here was edited by hand; every number
in `Table_S2_new.tsv`, `Table_S2_new.docx` and `REPORT.md` can be traced to a line in one of
these files.

## Contents

| Path | What it holds |
|---|---|
| `01_prepare_summary.json` | md5 verification of all nine input files, proteome sizes, CDS-row counts, the cross-check of the re-extracted pduCDE queries against the supplied reference FASTA |
| `gene_localisation.tsv` | one row per (genome, gene key): locus tag, protein accession, product, coordinates, length, and the annotation evidence used to make the call — including the “no CDS matched” rows |
| `02_search_summary.json` | parameters (k, N, BLOSUM62 gap costs, λ, K, thresholds), per-query timings, database sizes, non-standard-residue counts, and the k/N sensitivity matrix |
| `02b_extra_summary.json` | reciprocal and paralogue searches, the pduL sensitivity controls, and the CoA-transferase candidate sets |
| `coa_transferase_best_pairs.tsv` | for every CoA-transferase-annotated CDS in both genomes, its best partner in the other genome (the evidence for the scpC orthologue/paralogue distinction) |
| `candidates/*.tsv` | one table per (query, target proteome, configuration): the 50 (or 200) highest-seed targets with seed count, alignment length, identity, query coverage, raw score, bit score, E-value estimate and threshold verdict, sorted by score |
| `exhaustive/*.tsv` | the same columns for **every** protein of the proteome, i.e. the prefilter disabled — the authoritative source for the “not detected” rows |
| `table_rows.json` | the assembled table rows (intermediate form of `Table_S2_new.tsv`, with the source file:line attached) |

## Column conventions in `candidates/` and `exhaustive/`

* `rank` — position in the prefilter ranking (seed count); `score_rank` — position after refinement
  (raw alignment score). They differ when the prefilter and the alignment disagree.
* `seeds` — number of **distinct** query k-mers also present in that target (set intersection).
* `identity_pct` — identical columns / all aligned columns × 100.
* `aln_len` — columns of the local alignment.
* `coverage_pct` — query residues inside the alignment / query length × 100.
* `raw_score` — BLOSUM62 + gap open −11 / extend −1 raw score.
* `bit_score` — (λ·S − ln K)/ln 2 with λ = 0.267, K = 0.041.
* `evalue` — `K·m·n·exp(−λ·S)`, an estimate (see `Supplementary_Methods_Alignment.md` §4.4).
* `pass` — E < 1e-5 **and** identity ≥ 30 % **and** coverage ≥ 70 %.
