#!/usr/bin/env bash
# help.sh - the --help / -h texts of MEGANiseONT (sourced by bin/MEGANiseONT)
#
#   MEGANiseONT --help                         the whole program: modules, workflows, options that every part understands
#   MEGANiseONT --help-all                     everything: the main page followed by the page of every module and workflow
#   MEGANiseONT <module> --help                basecalling | cleanreads | MEGANise
#   MEGANiseONT <workflow> --help              basecalling-cleanreads-MEGANise (alias: all, MEGANiseONT), cleanreads-MEGANise, basecalling-cleanreads
#   MEGANiseONT check|report|workflows --help
#
# A page lists ONLY what belongs to it: the options every part understands (-i -o -n -c -t ...), the options of the modules
# in that part (a workflow = the options of its modules, one section per module), and nothing else.

# ---- small helpers ------------------------------------------------------------------------------------------------
_first_of() { set -- $1; case "$1" in blast) printf MEGANise;; *) printf '%s' "$1";; esac; }                       # first word of a chain
_in_chain() { case " $1 " in *" $2 "*) return 0;; esac; return 1; }  # _in_chain "a b c" b

# the module sections that belong to a chain (blast + MEGANise = one section MEGANise)
_sections() {
  local m out=""
  for m in $1; do
    case "$m" in blast) m=MEGANise;; esac
    case " $out " in *" $m "*) ;; *) out+="${out:+ }$m";; esac
  done
  printf '%s' "$out"
}

# ---- what a module does (one line each) ----------------------------------------------------------------------------
_about() {
  case "$1" in
    basecalling) echo "pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table";;
    cleanreads)  echo "duplex BAM/FASTQ -> clean FASTQ + FASTA (simplex parents removed, trimmed, porechop, NanoFilt)";;
    MEGANise)    echo "FASTA/FASTQ -> blastn against a local database -> BLAST XML -> .rma6 files for MEGAN (reads per taxon)";;
  esac
}
_usage_args() {  # $1 = first module of the chain, $2 = chain
  local extra=""
  case "$1" in basecalling|cleanreads) case " $2 " in *" MEGANise "*|*" blast "*) extra=" --blast-db DB";; esac;; esac
  case "$1" in
    basecalling) echo "-i POD5_DIR -o OUTDIR --kit KIT${extra} [options]";;
    cleanreads)  echo "-i INPUT -o OUTDIR --kit KIT${extra} [options]";;
    MEGANise) echo "-i READS -o OUTDIR --blast-db DB [options]";;
  esac
}
# description of a chain: "basecalling -> cleanreads -> MEGANise: pod5 folder -> .rma6 files"
_chain_about() {  # $1 = sections
  local first last start end
  first="$(_first_of "$1")"; last="${1##* }"
  case "$first" in basecalling) start="pod5 folder";; cleanreads) start="duplex BAM/FASTQ";; *) start="reads";; esac
  case "$last" in
    MEGANise) end=".rma6 files (reads per taxon)";;
    *) end="clean reads (stops before the next module)";;
  esac
  [ "$1" = "basecalling cleanreads" ] && end="duplex BAMs -> clean reads (stops after the clean reads)"
  echo "$(echo "$1" | sed 's/ / -> /g'): $start -> $end"
}

# ---- general options -----------------------------------------------------------------------------------------------
_opt_input() {   # $1 = first module of the chain
  case "$1" in
    basecalling) echo "  -i, --input DIR       pod5 folder; every folder below it that holds .pod5 files is analysed on its own";;
    cleanreads)
      echo "  -i, --input PATH      a BAM/FASTQ file, or a folder of them (nested folders: each folder on its own)"
      echo "                        without -i: the output of the previous module in -o";;
    MEGANise)
      echo "  -i, --input PATH      a FASTA/FASTQ file, or a folder of them; or BLAST XML file(s) = import only (then --fasta-dir)"
      echo "                        without -i: the output of the previous module in -o";;
  esac
}
_opt_output() {  # $1 = chain
  local m dirs=""
  for m in $1; do
    case "$m" in basecalling) dirs+=" 01_basecalling,";; cleanreads) dirs+=" 02_cleanreads,";; MEGANise) dirs+=" 03_MEGANise,";; esac
  done
  echo "  -o, --outdir DIR      output folder (creates${dirs} logs)"
}
_opt_common() {  # $1 = chain
  _opt_input "$(_first_of "$1")"
  _opt_output "$1"
  cat <<'EOF2'
  -n, --name NAME       run name (default: name of the output folder)
  -c, --config FILE     config file
  -t, --threads N       threads (default: all cores)
EOF2
}
_opt_general() {
  cat <<'EOF2'
  --set KEY=VALUE       override a config setting for this run
  --no-report | --force | --dry-run
  -h, --help
EOF2
}
_opt_nested() {  # $1 = chain
  local first; first="$(_first_of "$1")"
  echo "  --include-fail-skip   also analyse *_fail / *_skip folders"
  case "$first" in
    basecalling)
      if [ "$(echo "$1" | wc -w)" -gt 1 ]; then
        echo "  (--flat and --pool are not available when the run starts with basecalling; they work from cleanreads on)"
      fi;;
    cleanreads)
      echo "  --flat                one run for a nested input: one sample per sub-folder, results together"
      echo "  --pool                merge the reads of the files into ONE sample (with --flat: of all folders)";;
    *)        echo "  --flat                one run for a nested input: one sample per sub-folder, results together";;
  esac
}

# ---- options of the modules ----------------------------------------------------------------------------------------
_opt_kit() {
  cat <<'EOF2'
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (required)
  --multiplexed yes|no  override the kit lookup (unknown kits: MEGANiseONT asks)
EOF2
}
_opt_basecalling() {
  cat <<'EOF2'
  --model NAME          sup (default) | hac | fast | path to a model
  --keep-intermediate   keep simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on unclassified reads
  More: --set DORADO_EXTRA= / DORADO_DUPLEX_EXTRA= / DORADO_DEMUX_EXTRA=   (extra dorado options)
EOF2
}
_opt_cleanreads() {
  cat <<'EOF2'
  --min-q N             minimum average read Q (default 20)
  --min-len N           minimum read length (default 1000)
  More: --set USE_PORECHOP=0 | MIN_GC= | MAX_GC=   (default 0.01 / 0.99)
EOF2
}
_opt_blastdb() {
  cat <<'EOF2'
  --blast-db PATH       BLAST database, e.g. /db/nt (required)
  --blast-threads N     blastn threads (default 4)
EOF2
}
_opt_subset() {  # $1 = chain
  local def="a random 10 % of the reads"
  cat <<EOF2
  Which reads are blasted (at most ONE of these; default: $def)
    --bestQ-percent N     the best N % by read quality (FASTQ only)
    --longest-percent N   the longest N % of the reads
    --random-percent N    a random N % of the reads            --seed N (default 1)
EOF2
}
_opt_meganise() {
  cat <<'EOF2'
  --blast-only          stop after the BLAST XML files (no MEGAN import)
  --assign readCount|alignedBases   what MEGAN counts per taxon (default readCount)
  --fasta-dir DIR       the query FASTA files (needed when the input is BLAST XML)
  More: MEGAN_DIR in the config file; --set MEGAN_READS=short
EOF2
}

# ---- one page: title, alias line, chain (modules in order), the name to type -----------------------------------------
_page() {
  local title="$1" aka="$2" chain="$3" first secs s n=0
  first="$(_first_of "$chain")"; secs="$(_sections "$chain")"; for s in $secs; do n=$((n + 1)); done
  echo "MEGANiseONT $VERSION - $title"
  [ -z "$aka" ] || echo "$aka"
  echo
  echo "USAGE"
  echo "  MEGANiseONT ${4:-$title} $(_usage_args "$first" "$secs")"
  echo
  if [ "$n" -gt 1 ]; then _chain_about "$secs"; else _about "$secs"; fi
  echo
  echo "GENERAL OPTIONS"
  _opt_common "$chain"
  _opt_general | sed '$d'
  _opt_nested "$chain"
  echo "  -h, --help"
  echo
  for s in $secs; do
    case "$s" in
      basecalling) echo "BASECALLING OPTIONS"; _opt_kit; _opt_basecalling; echo;;
      cleanreads)
        echo "CLEANREADS OPTIONS"
        if ! _in_chain "$secs" basecalling; then _opt_kit; fi
        _opt_cleanreads; echo;;
      MEGANise) echo "MEGANISE OPTIONS"; _opt_blastdb; _opt_subset "$chain"; _opt_meganise; echo;;
    esac
  done
}

_examples() {  # $1 = topic
  echo "EXAMPLE"
  case "$1" in
    basecalling) echo "  MEGANiseONT basecalling -i pod5 -o results --kit SQK-NBD114-24 --model hac";;
    cleanreads)  echo "  MEGANiseONT cleanreads -i duplex_bams -o results --kit SQK-NBD114-24 --min-q 18";;
    MEGANise) cat <<'EOF2'
  MEGANiseONT MEGANise -i fasta -o results --blast-db /db/nt --blast-threads 8
  MEGANiseONT MEGANise -i xmls --fasta-dir fasta -o results --blast-db /db/nt      (BLAST XML already there: import only)
EOF2
    ;;
    "$W_FULL")  echo "  MEGANiseONT basecalling-cleanreads-MEGANise -i pod5 -o results --kit SQK-NBD114-24 --blast-db /db/nt";;
    "$W_CLEAN") echo "  MEGANiseONT cleanreads-MEGANise -i duplex_bams -o results --kit SQK-NBD114-24 --blast-db /db/nt";;
    "$W_BC")    echo "  MEGANiseONT basecalling-cleanreads -i pod5 -o results --kit SQK-NBD114-24";;
  esac
  echo
  case "$1" in
    MEGANise)  echo "Manual: docs/MEGANiseONT_Manual.md   (tutorials 6 and 7)";;
    *)         echo "Manual: docs/MEGANiseONT_Manual.md";;
  esac
}

# ---- the main page -------------------------------------------------------------------------------------------------
help_main() {
  local WF_TABLE
  WF_TABLE="$(printf '  %-33s %-26s %s\n' \
    "$W_FULL" "pod5 -> .rma6" "(alias: all)" \
    "$W_CLEAN" "duplex BAM/FASTQ -> .rma6" "" \
    "$W_BC" "pod5 -> clean reads" "")"
  cat <<EOF2
MEGANiseONT $VERSION - nanopore pod5 -> duplex reads -> clean reads -> BLAST + MEGAN

USAGE
  MEGANiseONT <module|workflow> -i INPUT -o OUTDIR [options]
  MEGANiseONT <module|workflow> --help        options of that part only

MODULES (each can be run alone)
  basecalling   pod5 folder -> duplex BAM per barcode
  cleanreads    duplex BAM/FASTQ -> clean FASTQ + FASTA
  MEGANise      reads -> blastn -> BLAST XML -> .rma6 files for MEGAN

WORKFLOWS (modules chained; -i = input of the first module)
$WF_TABLE
  Other chains: run the modules one after the other with the same -o.

OTHER COMMANDS
  check [module|workflow]   verify tools, GPU, databases
  report -o OUTDIR          rebuild the HTML report of a finished run
  workflows | version
  MakeSyntax "sentence"     write the complete command line(s) from a sentence; asks for what is missing

GENERAL OPTIONS (every module and workflow)
  -i, --input PATH      input of the first module
  -o, --outdir DIR      output folder
  -n, --name NAME       run name (default: name of the output folder)
  -c, --config FILE     config file
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override a config setting for this run
  --no-report | --force | --dry-run
  -h, --help            this page, or the page of a module / workflow

EXAMPLE
  MEGANiseONT $W_FULL -i pod5 -o results --kit SQK-NBD114-24 --blast-db /db/nt

More: MEGANiseONT <part> --help | --help-all | docs/MEGANiseONT_Manual.md
Other analyses (assembly, BLAST + MEGAN, trees): ONTanalyzer, https://github.com/ONT-sequence-analyses
EOF2
}

help_check() {
  cat <<EOF
MEGANiseONT $VERSION - check

USAGE
  MEGANiseONT check [module|workflow] [--kit NAME] [--blast-db PATH]

WHAT IT DOES
  Verifies the programs, the GPU (for dorado), the databases and the config for a module or workflow (default: everything) and
  prints one line per item. Nothing is run and nothing is written.

OPTIONS
  [module|workflow]     basecalling | cleanreads | MEGANise, or a workflow name
  -c, --config FILE     config file to check (default: ./MEGANiseONT.conf, ~/.config/MEGANiseONT/MEGANiseONT.conf, <bundle>/config/)
  --blast-db PATH       BLAST database to check (MEGANise)
  --kit NAME            sequencing kit to check
  -h, --help            this page

EXAMPLES
  MEGANiseONT check
  MEGANiseONT check MEGANise --blast-db /db/nt
EOF
}

help_report() {
  cat <<EOF
MEGANiseONT $VERSION - report

USAGE
  MEGANiseONT report -o OUTDIR

WHAT IT DOES
  Rebuilds the HTML report(s) of a finished run from the files in OUTDIR (a report is written automatically at the end of every
  run; use this after you changed something by hand, or when a run was stopped).

OPTIONS
  -o, --outdir DIR      the output folder of the run
  -h, --help            this page

EXAMPLE
  MEGANiseONT report -o /data/results/run1
EOF
}

help_makesyntax() {
  python3 -I "$ONTANALYZER_HOME/lib/makesyntax.py" --prog "MEGANiseONT" --home "$ONTANALYZER_HOME" -- --help
}

help_workflows() {
  cat <<EOF
MEGANiseONT $VERSION - workflows

USAGE
  MEGANiseONT workflows            list the workflows
  MEGANiseONT <workflow> --help    the options of one workflow

WORKFLOWS
  $W_FULL   (also: all)
  $W_CLEAN
  $W_BC
EOF
}

# help_topic NAME  (canonical module / workflow name, or main|check|report|workflows)
help_topic() {
  case "$1" in
    basecalling|cleanreads|MEGANise)
      local ch="$1"; [ "$1" != MEGANise ] || ch="blast MEGANise"
      _page "$1" "" "$ch" "$1"; _examples "$1";;
    "$W_FULL")  _page "workflow $W_FULL" "(alias: all, MEGANiseONT)" "$(workflow_chain "$W_FULL")" "$W_FULL"; _examples "$W_FULL";;
    "$W_CLEAN") _page "workflow $W_CLEAN" "" "$(workflow_chain "$W_CLEAN")" "$W_CLEAN"; _examples "$W_CLEAN";;
    "$W_BC")    _page "workflow $W_BC" "" "$(workflow_chain "$W_BC")" "$W_BC"; _examples "$W_BC";;
    check) help_check;;
    report) help_report;;
    workflows|workflow) help_workflows;;
    makesyntax) help_makesyntax;;
    *) help_main;;
  esac
}

help_all() {
  local t
  help_main
  for t in basecalling cleanreads MEGANise "$W_FULL" "$W_CLEAN" "$W_BC" makesyntax; do
    printf '\n%s\n\n' "================================================================================================"
    help_topic "$t"
  done
}
