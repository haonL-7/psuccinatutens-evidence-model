# Input provenance

| file | source | expected md5 | observed md5 | match |
|---|---|---|---|---|
| PS.Chromosome.fasta | Figshare 10.6084/m9.figshare.24486163, file id 43019167 (*P. succinatutens*) | 57dcc6b8282f445b9cc4616cc067d76c | 57dcc6b8282f445b9cc4616cc067d76c | yes |
| GCF_000188175.1_ASM18817v1_genomic.fna | NCBI FTP, GCF_000188175.1 (YIT 12067) | c7f7fe2bef2bc1bf6d88dfa657537c89 | c7f7fe2bef2bc1bf6d88dfa657537c89 | yes |
| PC.Chromosome.fasta | same DOI, file id 43019170 (*P. copri*) | not stated | 78faae56d068d37acbf4933dd22cc862 | n/a |
| OV.Chromosome.fasta | same DOI, file id 43019173 (*O. valericigenes*) | not stated | 83829b5a8130fe7b0c74e14bc4e0d3d7 | n/a |

Note on paths: the local working copy was **not available** in the run environment (`/mnt/local` exists but is empty).
The two files were therefore re-obtained from their authoritative sources. Sequence counts and
total lengths match the stated expectations exactly (PS 1 seq / 2,368,275 bp; YIT 96 seq /
2,121,954 bp), and both md5 values match the ones supplied in the request, which confirms
identity with the intended local copies.
