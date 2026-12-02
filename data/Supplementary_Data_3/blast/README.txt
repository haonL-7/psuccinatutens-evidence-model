blast_outputs — raw outputs behind Table S2 (rebuilt 2026-12-01)

Every number in Table_S2_new.docx / Table_S2_new.tsv is read from one of the files
below; the file name and line number are carried in the TSV "source" column and in
blast_outputs/results.json ("fwd_src", "rev_src", "pc_src", "yit_src", "jcm_src").

blast_version.txt ................................ BLAST+ version strings + run timestamp
md5_verification.txt / .json ..................... official vs local md5 of the 9 NCBI files
YIT_vs_JCM.blastp.tsv ............................ blastp, YIT proteins as query, JCM DB, E<=1e-5 (6,089 HSP rows)
JCM_vs_YIT.blastp.tsv ............................ blastp, reverse direction (6,117 HSP rows)
rbh_YIT_JCM_besthits.tsv ......................... top hit of every YIT protein (1,570 with a hit)
rbh_YIT_JCM_rbh.tsv .............................. the 1,417 mutual best-hit pairs  <-- panel A is taken from here
rbh_JCM_YIT_besthits.tsv / rbh_JCM_YIT_rbh.tsv ... same, JCM proteins as query
tblastn_PduCDE_vs_YIT12067.tsv ................... 0 rows: no HSP at E<=1e-10
tblastn_PduCDE_vs_JCM30894.tsv ................... 0 rows: no HSP at E<=1e-10
tblastn_PduCDE_vs_LT2_positivecontrol.tsv ........ 3 rows: the positive control (E = 0.0 / 1.89e-130 / 6.91e-108)
tblastn_PduCDE_vs_YIT12067_permissive.tsv ........ 124 rows, threshold relaxed to 1000: the "best E observed" when nothing passes
tblastn_PduCDE_vs_JCM30894_permissive.tsv ........ 700 rows, same purpose
tblastn_processcontrol_ScpA_vs_YIT12067.tsv ...... 3 rows: YIT scpA protein vs YIT genome, E = 0.0 at the scpA locus
tblastn_processcontrol_ScpA_vs_JCM30894.tsv ...... 6 rows: same query vs JCM genome, E = 0.0, 75.3%
results.json ..................................... all table values as parsed, with provenance

Two files are empty on purpose: an empty tblastn output IS the observation.
Output format (all files): BLAST tabular -outfmt
"6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp"
