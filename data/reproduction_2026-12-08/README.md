# Re-run of four analyses (2026-12-08)

These files are the scripts used to re-run the coverage, interval-alignment and second-workflow comparisons archived alongside them.

**Status of the scripts.** The original versions were not available when this re-run was made, so `run_blast.sh`, `rbh.py`, `assemble.py` and `verify_md5.py` were **reconstructed from the steps named in the task description**, because neither the original scripts nor the method document describing them could be obtained; they were not recovered. `coverage.py` and `aln_nw.py` are the scripts actually used for the coverage and interval re-runs. Where the original logic differed from the description, the reconstructed version may differ from what produced the published numbers.

| Analysis | Result on re-run | Agrees with the manuscript |
|---|---|---|
| Interval alignment (parasail 1.3.4, nuc44, g=10/1) | 99.950%, 3,986 bp, 2 mismatches, 0 gaps | yes |
| scpA / scpB / scpC protein identity (BLAST+ 2.17.0) | 100.000% (731 aa) / 100.000% (499 aa) / 99.805% (512 aa) | yes |
| Type-strain bases aligned to the porcine chromosome | 94.01% (1,986,566 / **2,113,054**) | **withdrawn**: the denominator is the summed length of sequences present in the PAF, not the assembly length (2,121,954 bp); the manuscript no longer reports a coverage value |
| Porcine genome covered | 89.75% (2,125,536 / 2,368,275) | **not reported**: the denominator matches the porcine assembly, but the numerator counts the union of aligned intervals rather than aligned bases, and no rule reproduces the earlier 84.5% |

Both coverage values are withdrawn together; neither the earlier pair nor the re-run pair is reported in the manuscript. The two are withdrawn on different grounds, set out in the Correction below: the type-strain figure for its denominator, the porcine figure for what its numerator counts. No threshold rule over the minimap2 output returns the earlier pair: the porcine-side value moves between 83.2% and 91.2% and the type-strain side between 93.0% and 96.6% as the alignment-length threshold is varied.

Inputs: both md5 checksums match the values recorded in `data/ani/README_ANI.md`.

## Correction (2026-12-08)

The coverage figures are **withdrawn, for two separate reasons.**

*Type-strain side.* `coverage.py` divides by the summed length of the sequences that appear in the PAF, not by the assembly length: 2,113,054 against 2,121,954 bp. The figure therefore does not describe assembly-wide coverage. Recomputing over the stated assembly length gives 93.62%, which is arithmetic on the same aligned-span total and does not stand in for a reproduced measurement.

*Porcine side.* The denominator (2,368,275) does match the porcine assembly, so this value is not defective for the same reason. It is withdrawn because the numerator is the size of the union of aligned intervals rather than a count of aligned bases, and because no rule over the same output reproduces the 84.5% previously reported.

The manuscript reports ANI and alignment fraction only. The per-task raw outputs for all four re-runs are in the numbered subdirectories beside this file.
