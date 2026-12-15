# Evidence-value model for *Phascolarctobacterium succinatutens*

Code and data supporting the manuscript **"Comparative genomics and evidence
assessment of *Phascolarctobacterium succinatutens* as a porcine probiotic
candidate"** (BMC Microbiology).

## In brief

- **Model.** A 23-edge mechanism network with a 158-row assumption register gives the support
  of four conjunctive functional claims and the expected information gain of five candidate
  porcine experiments. 22 self-checks in `model.py`, 148 in `conditional_eig.py`.
- **Sequence.** The porcine-derived isolate versus the type strain: average nucleotide
  identity 98.94% in both directions, alignment fractions 78.7% and 94.4%; an scpB–scpC
  block of 7,025 bp whose 3,986-bp interval is 99.95% identical.
- **Run.** From the repository root: `cd code/model && python model.py`, then
  `cd ../conditional_eig && python conditional_eig.py`. Needs numpy and matplotlib.
- **Cite.** Concept DOI 10.5281/zenodo.24738929; this version v3.5.1.

This repository is the citable record of the computation. The manuscript and its
supplementary tables are submitted separately.

The model turns a 23-edge mechanism network plus a register of declared
assumptions into two quantities: the support of each conjunctive functional
proposition, and the expected information gain of five candidate porcine
experiments. Every number is a model probability under the stated priors, network structure and
independent-edge assumption, so it describes the model rather than a calibrated
probability of efficacy. The ranking is unstable: the nominal order recurs in 9.1%
of parameter draws.

## Contents

```
code/model/            the evidence-value model
  model.py               reads the two TSV inputs, writes results/ and prints 22 self-checks
  edges.tsv              23 edges: relation, scope, studies, prior and range
  assumptions.tsv        158-row assumption register (detection performance, costs, weights)
  roundtrip_check.py     proves assumptions.tsv is an input: edits one field, re-runs, restores
  MODEL_METHODS.md       method description
code/conditional_eig/  conditional information gain between the two leading designs
  conditional_eig.py     imports ../model/model.py read-only; writes results/ and 148 self-checks
  assumptions_addendum.tsv
  MODEL_METHODS_ADDENDUM.md
code/figure_scripts/   the six figure scripts
  Figure1_genus.py, Figure2_pathway.py, Figure3_map.py,
  Figure4_network.py, Figure5_priority.py, FigureS1_composition.py
data/Supplementary_Data_1/   search log, screening decisions, 13-study ledger
data/Supplementary_Data_3/   BLAST+ 2.17.0 and Smith-Waterman outputs behind Table S2
data/ani/                    fastANI 1.34 output, both directions, with README_ANI.md
data/scpBC_interval/         the 3,986-bp interval: sequences, alignment, record
data/reproduction_2026-12-08/  re-run of four analyses: commands, versions, raw outputs
```

Version history: `CHANGELOG.md`.

## Language of the records

Several files under `data/` and `code/` are written in Chinese. They are the working
records made at the time of the analysis and are kept verbatim; they carry the scan
dates, screening decisions and interval coordinates that the English files cite.

## Requirements

Python 3.9+, `numpy`, `matplotlib`, and `python-docx` only if you re-export
documents (not needed here). No network access is required: all inputs are in
the repository.

```bash
pip install numpy matplotlib
```

## Quick start

Run from the repository root. Each step writes only inside `results/` or
`output/`, both of which are git-ignored.

```bash
cd code/model       && python model.py             # ~20 s
cd ../conditional_eig && python conditional_eig.py # ~5 s
cd ../figure_scripts && python Figure4_network.py && python Figure5_priority.py
```

Expected final lines:

```
done: 22 checks pass; ranking D1>D2>D3>D4>D5
checks 148, failed 0
```

Optional: re-derive the parameter round-trip proof (six model runs, ~2 min).
It edits `assumptions.tsv`, re-runs the model, restores the file and asserts
that the restored file is byte-identical.

```bash
cd code/model && python roundtrip_check.py   # prints "round trip verified"
```

## How to tell the run is correct

Both scripts check their own outputs and write the result to a file. `model.py` writes
`results/selfcheck.tsv` and `results/selfcheck.txt`; every one of the 22 rows
must read PASS. The checks cover normalisation, the martingale identity for the
posterior mean of each claim, equality of the entropy difference with the
expected KL, the two chain rules used by the conditional decomposition, and
the Fréchet bracket.

Reference hashes of the delivered outputs (SHA-256, first 32 hex digits):

| file | sha256 |
|---|---|
| `code/model/results/claim_support.tsv` | `80d425d26e2d54deb982dc2db192f140` |
| `code/conditional_eig/results/conditional_eig.tsv` | `d7da52ec4979525b229e0a5055f75392` |
| `figures/Figure4_network.png` | `871d0d4711cbe33b90c9fd412790bd37` |
| `figures/Figure5.png` | `fc5ae94c6d0acd2f5d7176ec8a204b47` |

The two TSV files are text and byte-stable: matching those two hashes reproduces the
reported numbers. The two PNG files are the archived copies; their bytes depend on the
matplotlib build, so a re-run is better compared visually than by hash.

## What is deliberately not included

The genome assemblies used in the sequence comparisons are public data and are
not redistributed here: the porcine-isolate chromosome (Figshare
10.6084/m9.figshare.24486163), the type strain (GCF_000188175.1) and the two
control assemblies, *Prevotella copri* and *Oscillibacter valericigenes*, from
the same Figshare release. `data/Supplementary_Data_3/blast/md5_verification.txt`
records the official checksums used at the time of the searches.

The `superseded/` directory that `model.py` can produce holds the pre-split
three-panel figure; it is not part of the published figures.

## Note on recorded paths

Two files under `data/Supplementary_Data_3/smith_waterman/outputs/` are the
verbatim outputs of the alignment workflow and record the staging directory
the run used. They are left unedited so that the delivered outputs remain the
files that were checked; the scripts beside them read `SW_DATA` and `SW_OUT`
instead of any fixed path.

## Licence

Code under `code/` is MIT (see `LICENSE`). Data under `data/` is CC BY 4.0
(see `LICENSE-DATA`). The parameters in `code/model/*.tsv` are treated as
code: MIT.

## Citation

Archived at Zenodo: **[10.5281/zenodo.24738929](https://doi.org/10.5281/zenodo.24738929)**
is the concept DOI and always resolves to the newest version; the version DOI of
this release (v3.5.0) is **10.5281/zenodo.24973010**.

```
Liu H, Feng W. Comparative genomics and evidence assessment of
Phascolarctobacterium succinatutens as a porcine probiotic candidate:
evidence-value model and sequence comparisons. Zenodo.
https://doi.org/10.5281/zenodo.24738929
```

`CITATION.cff` carries the concept DOI.

## Contact

Liu Haoan — haon.liu@outlook.com ORCID 0009-0008-1764-0908
Wen Feng — wfeng@yulinu.edu.cn (corresponding author)


## Superseded analyses, kept for the record

These were removed from the manuscript and from its Supplementary Information so
that the submitted text states what the model now holds, without asking a reader
to audit earlier drafts. They are recorded here because the corrections are part
of how the model reached its present form.

**The chain minimum was read as a probability.** An early version took the
smallest edge posterior in a chain as the support of that chain, and on that
basis reported the propionate-mediation proposition as the best supported of the
four, at 0.789. A minimum over edges is only the Fréchet upper end, attainable
under comonotone coupling; it is not the probability of a conjunction, and it
cannot carry an information value. Under the present register the same
proposition has bracket [0, 0.56] and independent-edge value 0.034, and the
mediation chain ranks second of the three chained propositions.

**A joint model that failed its own identity.** An attempt to build an expected
gain directly on the chain minimum failed the posterior-mean consistency
identity, with a residual of up to 0.16 in probability units. A study-correlated
mixture was therefore not carried forward.

**Priors that also entered their likelihood.** The first rebuild let a prior over
an edge also enter that edge's likelihood. All four proposition posteriors fell
once the priors stopped doubling as evidence; that fall follows from the
background judgement adopted, not from any arithmetic necessity of removing the
duplicate.

**Two sequence claims that the measured values displaced.** The pduCDE panel
originally reported the cluster as present in the type strain and absent from
JCM 30894; measured BLAST+ values under the stated parameters show no pduC,
pduD or pduE in either genome. The scp comparison was first made between two
human-derived strains and treated as evidence for porcine strains; it is now
reported directly from the porcine-derived isolate, at 98.9% average nucleotide
identity to the type strain.
