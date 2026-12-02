# Supplementary Methods — BLAST reconstruction of Table S2

Everything below is what was actually executed on 1 December 2026, in this order, from the directory
a local working directory. A reader with network access and the same three RefSeq assemblies can
rerun it end to end and obtain the same numbers.

---

## 0. Software

| Item | Value |
|---|---|
| BLAST+ | **2.17.0** (`blastp: 2.17.0+`, `Package: blast 2.17.0, build Jul  1 2025 08:57:20`; recorded in `blast_outputs/blast_version.txt`) |
| BLAST+ package | `ncbi-blast-2.17.0+-x64-win64.tar.gz`, 143,400,333 bytes, from `https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/` |
| Shell | Windows MSYS2 bash (system `tar`, system `curl` 8.22.0 with `--ssl-no-revoke`; **no `gzip`, no `md5sum`** in this shell) |
| Python | bundled CPython (`load_workspace_dependencies().python`); numpy available, **biopython not available**, so all parsing is plain Python over BLAST tabular output |
| Date of all downloads and searches | 2026-12-01 (searches started 12:15:26 UTC) |

---

## 1. Data provenance and md5 verification

Download command (one file per URL; `--ssl-no-revoke` is required on this host because the Windows
schannel backend cannot complete a revocation check against ftp.ncbi.nlm.nih.gov):

```bash
curl -sS --ssl-no-revoke --retry 5 --retry-all-errors -O <URL>
```

| Local file | FTP directory | Bytes | md5 published by NCBI | md5 of local copy | Match |
|---|---|---|---|---|---|
| `GCF_000188175.1_ASM18817v1_protein.faa.gz` | `/genomes/all/GCF/000/188/175/GCF_000188175.1_ASM18817v1/` | 412,226 | `a41082db92d45dec9a4b37828d505f9f` | `a41082db92d45dec9a4b37828d505f9f` | yes |
| `GCF_000188175.1_ASM18817v1_genomic.fna.gz` | same | 633,950 | `25c3f87eb5cf044c0616d5d37c82942b` | `25c3f87eb5cf044c0616d5d37c82942b` | yes |
| `GCF_000188175.1_ASM18817v1_genomic.gff.gz` | same | 197,443 | `a75edf515aec4bacb289aa2d1e9b8857` | `a75edf515aec4bacb289aa2d1e9b8857` | yes |
| `GCF_003945365.1_PFJ30894_01_protein.faa.gz` | `/genomes/all/GCF/003/945/365/GCF_003945365.1_PFJ30894_01/` | 485,837 | `bf66e63c2b7329ee7b644c7f8a2e7938` | `bf66e63c2b7329ee7b644c7f8a2e7938` | yes |
| `GCF_003945365.1_PFJ30894_01_genomic.fna.gz` | same | 724,891 | `1870fccebde7747dc56d8766288b087a` | `1870fccebde7747dc56d8766288b087a` | yes |
| `GCF_003945365.1_PFJ30894_01_genomic.gff.gz` | same | 225,404 | `3422148781eac49d51933d65bd632f61` | `3422148781eac49d51933d65bd632f61` | yes |
| `GCF_000006945.2_ASM694v2_protein.faa.gz` | `/genomes/all/GCF/000/006/945/GCF_000006945.2_ASM694v2/` | 952,629 | `13f653819de253a1ce5e3c4436ce93ca` | `13f653819de253a1ce5e3c4436ce93ca` | yes |
| `GCF_000006945.2_ASM694v2_genomic.fna.gz` | same | 1,471,540 | `3d4db127af17ce499dfec8cad09d4323` | `3d4db127af17ce499dfec8cad09d4323` | yes |
| `GCF_000006945.2_ASM694v2_genomic.gff.gz` | same | 549,128 | `47d486b499263e351595a35a90e90318` | `47d486b499263e351595a35a90e90318` | yes |

The three `md5checksums.txt` files are kept as `data/YIT12067_md5checksums.txt`,
`data/JCM30894_md5checksums.txt`, `data/LT2_md5checksums.txt`; the comparison is stored in
`blast_outputs/md5_verification.txt` and re-runnable with `python verify_md5.py`.

Decompression (the shell has no `gzip`): `python decompress.py`, which writes the plain FASTA with
Python's `gzip` module. Sizes after decompression (bytes; sequence counts from the FASTA):
YIT 12067 proteome 795,344 B = 1,983 proteins; JCM 30894 proteome 931,187 B = 2,288 proteins;
genomes 2,158,160 B / 2,485,141 B. The *S. enterica* LT2 proteome was **not** decompressed and is not
used in any `blastp` search: the three PduC/D/E sequences were taken from the `.gz` directly by
`extract_pduce.py` (lengths 554 / 224 / 173 aa), and the LT2 genome sequence (5,013,482 B) is the only
LT2 file used, as the positive-control tblastn database.

---

## 2. Databases

`makeblastdb` 2.17.0 on this host rejects any `-out` value that contains a directory component
(*"NCBI C++ Exception … CBuildDatabase::CreateDirectories() - You do not have write permissions on
'db'"*), so each database is built in the working directory and then moved into `db/`:

```bash
BIN=bin/ncbi-blast-2.17.0+/bin
makedb() { $BIN/makeblastdb.exe -in "$1" -dbtype "$2" -out "$3" $4 > "logs/makeblastdb_$3.log" 2>&1; mv "$3".* db/; }

makedb data/GCF_000188175.1_ASM18817v1_protein.faa prot YIT12067_prot '-parse_seqids'
makedb data/GCF_003945365.1_PFJ30894_01_protein.faa  prot JCM30894_prot  '-parse_seqids'
makedb data/GCF_000188175.1_ASM18817v1_genomic.fna   nucl YIT12067_nucl  ''
makedb data/GCF_003945365.1_PFJ30894_01_genomic.fna  nucl JCM30894_nucl  ''
makedb data/GCF_000006945.2_ASM694v2_genomic.fna     nucl LT2_nucl      ''
```

Note: `-parse_seqids` makes the database report RefSeq accessions in the `ref|WP_…|` form; all scripts
here strip the wrapper before matching (see `norm()` in `rbh.py` and `assemble.py`).

---

## 3. Reciprocal BLASTp

```bash
OUTFMT='6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp'

$BIN/blastp.exe -query data/GCF_000188175.1_ASM18817v1_protein.faa -db db/JCM30894_prot \
  -evalue 1e-5 -outfmt "$OUTFMT" -out blast_outputs/YIT_vs_JCM.blastp.tsv

$BIN/blastp.exe -query data/GCF_003945365.1_PFJ30894_01_protein.faa -db db/YIT12067_prot \
  -evalue 1e-5 -outfmt "$OUTFMT" -out blast_outputs/JCM_vs_YIT.blastp.tsv
```

**Parameters — everything except the E-value threshold is the BLAST+ 2.17.0 default:**
task `blastp`; matrix BLOSUM62; gap open 11 / gap extend 1; word size 3; composition-based statistics
on; SEG low-complexity filtering on (query); `-max_target_seqs` default (500); `-evalue 1e-5`.

**Reciprocal best hit (RBH) definition** (`rbh.py`): let b(a) be the highest-bitscore subject of query
*a* (ties broken by lower E value, then higher identity, then longer alignment). The pair (a, b) is an
RBH if b(b) = a. Output: `blast_outputs/rbh_YIT_JCM_rbh.tsv` (1,417 pairs) and the mirror-image
`rbh_JCM_YIT_rbh.tsv`; the full best-hit table for every query is in `*_besthits.tsv`.

---

## 4. tblastn for pduCDE, with controls

Query set: **PduCDE of *Salmonella enterica* subsp. *enterica* serovar Typhimurium str. LT2
(GCF_000006945.2)** — NP_460985.1 (PduC, propanediol dehydratase large subunit, 554 aa),
NP_460986.1 (PduD, medium subunit, 224 aa), NP_460987.1 (PduE, small subunit, 173 aa). Extracted with
`python extract_pduce.py` into `refs/PduCDE_Senterica_LT2.faa`; the headers keep the subunit name and
the accession, e.g. `>PduC_propanediol_dehydratase_large_subunit|NP_460985.1`.

```bash
Q=refs/PduCDE_Senterica_LT2.faa
$BIN/tblastn.exe -query $Q -db db/YIT12067_nucl -evalue 1e-10 -outfmt "$OUTFMT" -out blast_outputs/tblastn_PduCDE_vs_YIT12067.tsv
$BIN/tblastn.exe -query $Q -db db/JCM30894_nucl  -evalue 1e-10 -outfmt "$OUTFMT" -out blast_outputs/tblastn_PduCDE_vs_JCM30894.tsv
$BIN/tblastn.exe -query $Q -db db/LT2_nucl      -evalue 1e-10 -outfmt "$OUTFMT" -out blast_outputs/tblastn_PduCDE_vs_LT2_positivecontrol.tsv

# diagnostic only: same query, threshold relaxed, to report the best E value actually observed when nothing passes 1e-10
$BIN/tblastn.exe -query $Q -db db/YIT12067_nucl -evalue 1000 -max_target_seqs 5 -outfmt "$OUTFMT" -out blast_outputs/tblastn_PduCDE_vs_YIT12067_permissive.tsv
$BIN/tblastn.exe -query $Q -db db/JCM30894_nucl  -evalue 1000 -max_target_seqs 5 -outfmt "$OUTFMT" -out blast_outputs/tblastn_PduCDE_vs_JCM30894_permissive.tsv

# process control: are the two target nucleotide databases searchable at all?
C=refs/ScpA_YIT12067_control.faa     # YIT scpA protein WP_009144832.1, 731 aa
$BIN/tblastn.exe -query $C -db db/YIT12067_nucl -evalue 1e-10 -outfmt "$OUTFMT" -out blast_outputs/tblastn_processcontrol_ScpA_vs_YIT12067.tsv
$BIN/tblastn.exe -query $C -db db/JCM30894_nucl  -evalue 1e-10 -outfmt "$OUTFMT" -out blast_outputs/tblastn_processcontrol_ScpA_vs_JCM30894.tsv
```

tblastn parameters: task `tblastn`, BLOSUM62, gap open 11 / extend 1, word size 3, composition-based
statistics on, SEG on, `-max_target_seqs` default (500) except in the two diagnostic runs (5).

**Results (verbatim):**

| Search | E ≤ 1e-10 | best E when relaxed to 1000 |
|---|---|---|
| PduCDE vs YIT 12067 | **0 HSP** | 0.59 (PduC), 11 (PduD), 0.59 (PduE) |
| PduCDE vs JCM 30894 | **0 HSP** | 3.0 (PduC), 5.1 (PduD), 1.7 (PduE) |
| PduCDE vs LT2 (positive control) | 3 HSP | E = 0.0 (NC_003197.2:2,117,955–2,119,616), 1.89e-130 (2,119,630–2,120,301), 6.91e-108 (2,120,319–2,120,837) |
| YIT scpA vs YIT genome (process control) | 3 HSP | E = 0.0, 100 % over 731 aa, NZ_GL830857.1:42,749–44,941 |
| YIT scpA vs JCM genome (process control) | 6 HSP | E = 0.0, 75.3 % over 726 aa, NZ_AP019004.1:872,186–874,360 |

Why LT2 and not another strain: JCM 30894 was itself the object under test (the old table asserted it
carries the cluster), so an external carrier was needed. LT2's 21-gene pdu operon is the reference
system for propanediol utilisation and its three dehydratase subunits are curated RefSeq proteins, so a
self-hit at E = 0 is a checkable expectation. *P. freudenreichii* was considered and rejected only
because its pduCDE proteins are less uniformly curated in RefSeq.

---

## 5. From BLAST output to table

```bash
python rbh.py           # -> blast_outputs/rbh_YIT_JCM_rbh.tsv (1,417 pairs), rbh_JCM_YIT_rbh.tsv, *_besthits.tsv
python assemble.py      # -> blast_outputs/results.json  (every number + the file:line it came from)
python build_outputs.py # -> Table_S2_new.tsv, Table_S2_new.docx
```

`verify_table.py` is an independent check: it re-opens every file:line cited in Table_S2_new.tsv and
compares identity, alignment length, E value, coverage and both accession identities with what the
table prints. It reports 0 failures. (Identity is printed to one decimal place in the table; the raw
three-decimal values are in the BLAST output and in results.json.)

`assemble.py` contains no hard-coded measurements: gene → query accession assignments are the only
inputs, and every number (E value, identity, alignment length, coverage, sequence lengths, both locus
tags) is read from the parsed BLAST tables and the GFF-derived `refs/*_cds.tsv`. `results.json`
carries a `fwd_src`/`rev_src` field of the form `file:line` for each row, and the TSV exposes the same
references in its `source` column.

---

## 6. Files produced

```
tables2/
├── Table_S2_new.docx            new supplementary table (caption, panel A, panel B, notes)
├── Table_S2_new.tsv             same content, machine-readable, with file:line provenance
├── REPORT.md                    the 18 old→new checks, anomalies, aggregate numbers
├── Supplementary_Methods_BLAST.md   this file
├── run_blast.sh                 exact command sequence (databases + all searches)
├── verify_table.py              re-checks every number in the table against its cited output line
├── verify_md5.py, decompress.py, extract_pduce.py, extract_control.py, rbh.py, assemble.py, build_outputs.py
├── data/                        9 md5-verified .gz files + 3 md5checksums.txt + decompressed FASTA
├── refs/                        query FASTA, YIT12067_cds.tsv, JCM30894_cds.tsv, LT2_cds.tsv
├── db/                          five BLAST databases
├── logs/                        makeblastdb logs
└── blast_outputs/
    ├── blast_version.txt            versions + run timestamp
    ├── md5_verification.txt/.json   official vs local md5, per file
    ├── YIT_vs_JCM.blastp.tsv        6,089 HSP rows
    ├── JCM_vs_YIT.blastp.tsv        6,117 HSP rows
    ├── rbh_YIT_JCM_rbh.tsv          1,417 mutual best-hit pairs          <-- table panel A
    ├── rbh_YIT_JCM_besthits.tsv     best hit of every YIT protein
    ├── rbh_JCM_YIT_rbh.tsv / _besthits.tsv   reverse-direction equivalents
    ├── tblastn_PduCDE_vs_YIT12067.tsv          0 rows (empty by construction)
    ├── tblastn_PduCDE_vs_JCM30894.tsv          0 rows
    ├── tblastn_PduCDE_vs_LT2_positivecontrol.tsv   3 rows              <-- positive control
    ├── tblastn_PduCDE_vs_YIT12067_permissive.tsv   124 rows            <-- "best E observed"
    ├── tblastn_PduCDE_vs_JCM30894_permissive.tsv   700 rows
    ├── tblastn_processcontrol_ScpA_vs_YIT12067.tsv  3 rows
    ├── tblastn_processcontrol_ScpA_vs_JCM30894.tsv  6 rows
    └── results.json                 all table values with provenance
```

Two files are intentionally empty: an empty `tblastn` output is the observation ("no HSP at
E ≤ 1e-10"), and it is not fabricated or padded.

---

## 7. Known limitations

* Percent identity and query coverage are single-HSP values from the YIT → JCM direction; the reverse
  direction gives identical numbers for all three pairs (visible in `rbh_JCM_YIT_rbh.tsv`).
* The two proteomes are RefSeq *annotations*; a gene missed by the annotation is invisible to a
  proteome-vs-proteome BLASTp. The tblastn control partly covers this for pduCDE, because it searches
  the nucleotide six frames directly rather than the annotated proteome.
* Gene→function assignment for scpA/scpB/scpC rests on RefSeq product names plus synteny. Where the
  annotation and the measurement disagree (scpC), both are reported — see REPORT.md §4.3.
* pduCDE absence was tested with one query set (LT2). A divergent, LT2-unrelated PduCDE would not be
  detected by this query; the pduL annotation in JCM 30894 (§4.5 of REPORT.md) is the reason to keep
  that caveat visible.
