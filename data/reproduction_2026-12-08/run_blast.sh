#!/usr/bin/env bash
# run_blast.sh -- rebuild of the script referenced by Supplementary_Methods_BLAST.md
# NOT the original file (original was not found on disk). Reconstructed from the
# methods description: pairwise BLAST of query proteins against a protein DB.
#
# Usage: run_blast.sh <query.faa> <subject.faa|db_prefix> <out.tsv> [blastp|blastn] [evalue]
set -euo pipefail

QUERY=${1:?query fasta}
SUBJ=${2:?subject fasta or db prefix}
OUT=${3:?output tsv}
PROG=${4:-blastp}
EVAL=${5:-1e-5}

BLAST_BIN=${BLAST_BIN:-blastp}
BLAST_BIN=$(dirname "$(command -v "$PROG")")

DBPREFIX="${SUBJ%.faa}"
if [[ "$SUBJ" == *.faa ]]; then
  DBPREFIX="${SUBJ%.faa}.db"
  if [[ ! -f "${DBPREFIX}.pin" && ! -f "${DBPREFIX}.phr" ]]; then
    makeblastdb -in "$SUBJ" -dbtype prot -out "$DBPREFIX" >/dev/null
  fi
else
  DBPREFIX="$SUBJ"
fi

FMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"

"$PROG" -query "$QUERY" -db "$DBPREFIX" -evalue "$EVAL" -outfmt "$FMT" -out "$OUT"

echo "wrote $OUT ($(wc -l < "$OUT") records) using $PROG $($PROG -version | head -1)"
