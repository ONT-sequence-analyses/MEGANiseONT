#!/usr/bin/env bash
# MODULE meganise - reads (FASTA/FASTQ) -> BLAST XML -> MEGAN .rma6 (+ taxonomy summary per sample)
#
# in : MEGANISE_IN   ONE FASTA/FASTQ file (.gz ok) or a folder with FASTA/FASTQ files (1 sample per file)
#      MEGANISE_DIR  output folder
#      BLAST_DB      BLAST database, e.g. /db/nt   (also the source of the TaxIDs for MEGAN)
#      MEGAN_DIR     MEGAN Community Edition folder (contains tools/blast2rma and tools/rma2info)
#      Reads that are blasted: a RANDOM 10 % by default. RANDOM_PERCENT / LONGEST_PERCENT / BEST_Q_PERCENT choose
#      another subset (at most one), ALL_READS=1 uses every read.
# out: $MEGANISE_DIR/<sample>.fasta-10-10e30-nt.rma6        MEGAN file
#      $MEGANISE_DIR/<sample>.fasta-10-10e30-nt.summary.txt rma2info -m -c2c Taxonomy -n true -s
#      $MEGANISE_DIR/acc2taxid.tsv                           Accession<TAB>TaxID table (from the BLAST database), passed to blast2rma
#      $MEGANISE_DIR/megan_batch_summary_*.csv, megan_logs/  read-count cross-check and logs
#      $MEGANISE_DIR/blast_xml/                              the BLAST XML files and blast_xml/fasta/ = the query FASTA files
set -euo pipefail
# shellcheck disable=SC1091
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
set_defaults

: "${MEGANISE_IN:?MEGANISE_IN is not set}"
: "${MEGANISE_DIR:?MEGANISE_DIR is not set}"
validate_subset

export BLAST_IN="$MEGANISE_IN"
export BLAST_DIR="$MEGANISE_DIR/blast_xml"
export XML_DIR="$BLAST_DIR"
export FASTA_DIR="$BLAST_DIR/fasta"
export MEGAN_OUT="$MEGANISE_DIR"

log "MEGANISE: reads -> BLAST XML -> .rma6 -> taxonomy summary"
log "  reads from : $MEGANISE_IN"
log "  reads used : $(subset_label)"
log "  output     : $MEGANISE_DIR"

bash "$LIB/_blast_xml.sh"
bash "$LIB/_xml2rma.sh"
