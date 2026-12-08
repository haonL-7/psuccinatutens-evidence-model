# ANI comparison: porcine isolate vs type strain (fastANI 1.34)

## Version

```
fastANI --version
version 1.34
```

## Inputs

| Role | File | md5 | Contigs | Length |
|---|---|---|---|---|
| Query (porcine isolate) | `PS.Chromosome.fasta` (Figshare 10.6084/m9.figshare.24486163, file ID 43019167) | `57dcc6b8282f445b9cc4616cc067d76c` | 1 (`>Chromosome1 circular`) | 2,368,275 bp |
| Reference (type strain YIT 12067) | `GCF_000188175.1_ASM18817v1_genomic.fna` (NCBI RefSeq) | `c7f7fe2bef2bc1bf6d88dfa657537c89` | 96 | 2,121,954 bp |
| Control 1 | `f43019170.fasta` — *Prevotella copri*, same Figshare release | `78faae56d068d37acbf4933dd22cc862` | — | 3,327,332 bp |
| Control 2 | `f43019173.fasta` — *Oscillibacter valericigenes*, same Figshare release | `83829b5a8130fe7b0c74e14bc4e0d3d7` | — | 4,408,800 bp |

### How to check the inputs

The md5 values above were computed on the files actually used for both runs. A reader who obtains the same two public files can confirm identity by recomputing them:

```
md5sum PS.Chromosome.fasta GCF_000188175.1_ASM18817v1_genomic.fna
```

Both files are public: the porcine chromosome from Figshare 10.6084/m9.figshare.24486163 (file ID 43019167), the type strain from the NCBI RefSeq assembly directory for GCF_000188175.1. If the md5 values match this table, the runs reported below were made on the same sequences.

## Commands (`-t 3` = three threads; input paths were relative to the run directory)

```
fastANI -q pig/PS.fasta -r ref/GCF_000188175.1_ASM18817v1_genomic.fna -k 16 --fragLen 3000 -o out/ani_ps_vs_yit.tsv -t 3
fastANI -q ref/GCF_000188175.1_ASM18817v1_genomic.fna -r pig/PS.fasta -k 16 --fragLen 3000 -o out/ani_yit_vs_ps.tsv -t 3
fastANI -q pig/PS.fasta -r pig/f43019170.fasta -k 16 --fragLen 3000 -o out/ani_ps_vs_pc.tsv -t 3
fastANI -q pig/PS.fasta -r pig/f43019173.fasta -k 16 --fragLen 3000 -o out/ani_ps_vs_ov.tsv -t 3
```

## Raw output

`ani_ps_vs_yit.tsv` (72 B, md5 `b3be604eb305106a5e075c3bf2ee4c80`)

```
pig/PS.fasta	ref/GCF_000188175.1_ASM18817v1_genomic.fna	98.9382	621	789
```

`ani_yit_vs_ps.tsv` (72 B, md5 `715bd884ba68c0b6a921c82e9f0ee23d`)

```
ref/GCF_000188175.1_ASM18817v1_genomic.fna	pig/PS.fasta	98.9418	627	664
```

Column order is query, reference, ANI %, bidirectional fragment count, total query fragments.

## Alignment fraction

fastANI reports the number of query fragments with at least one mapping and the total number of query fragments; the ratio of the two is the alignment fraction.

| Direction | Mapped / total | Alignment fraction |
|---|---|---|
| PS as query, YIT as reference | 621 / 789 | **78.7%** |
| YIT as query, PS as reference | 627 / 664 | **94.4%** |

## The two control comparisons

Both control runs produced **empty output files** (0 B, md5 `d41d8cd98f00b204e9800998ecf8427e`). At its default thresholds fastANI reports nothing, which is its way of saying that no genome-wide correspondence was found at the default minimum.

An earlier check with minimap2 2.30 (preset asm5) returned four mappings for *P. copri* and eight for *O. valericigenes*, giving 75.12% and 78.72%. **The raw output of that minimap2 run is not archived in this package**; only these summary values were recorded. They are reported here so that the provenance of numbers that appeared in an earlier draft is traceable, and they are **not** used as genome-wide ANI estimates: they come from a different tool, and they lie below the 80-100% range over which fastANI is calibrated.

## What these files support

The ANI values support assignment of the porcine-derived isolate to *P. succinatutens*. They do not by themselves exclude contamination or a chimeric assembly; no assembly-integrity claim is made from them.

## Genome coverage: withdrawn

An earlier draft of this file reported 94.9% of type-strain bases aligned to the porcine chromosome and 84.5% of the porcine genome covered, and a later re-run reported 94.01% (1,986,566 of 2,113,054) and 89.75% (2,125,536 of 2,368,275).

**All four values are withdrawn, for two separate reasons.**

*Type-strain side:* the re-run script divides by the summed length of the sequences that appear in the PAF, not by the assembly length. 2,113,054 is that summed PAF length, while the type-strain assembly reported above is 2,121,954 bp, so 94.01% does not describe assembly-wide coverage. Recomputing over the stated assembly length gives 93.62%, but that is arithmetic on the same aligned-span total rather than a reproduced measurement.

*Porcine side:* the denominator here (2,368,275) does match the porcine assembly, so the value is not defective for the same reason. It is withdrawn because it is the size of the union of aligned intervals from the same run, which counts alignment spans rather than aligned bases, and because no rule over that output reproduces the 84.5% previously reported. The two sides are therefore not withdrawn on one shared ground, and neither is replaced by a substitute figure.

The manuscript reports average nucleotide identity and alignment fraction only, and states that coverage was estimated but draws no coverage conclusion from it. The withdrawal record, with the per-task raw outputs, is in `../reproduction_2026-12-08/`.
