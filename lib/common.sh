#!/usr/bin/env bash
# Shared helpers for MEGANiseONT. Sourced by bin/MEGANiseONT and by the module scripts.

MEGANISEONT_HOME="${MEGANISEONT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
LIB="$MEGANISEONT_HOME/lib"

_ts()  { date '+%Y-%m-%d %H:%M:%S'; }
log()  { printf '[%s] %s\n' "$(_ts)" "$*" >&2; }
warn() { printf '[%s] WARNING: %s\n' "$(_ts)" "$*" >&2; }
die()  { printf '[%s] ERROR: %s\n' "$(_ts)" "$*" >&2; exit 1; }

is_dry() { [ "${DRY_RUN:-0}" = 1 ]; }

# print a command the way a shell would need it typed
log_cmd() { local s="" a; for a in "$@"; do s+=" $(printf '%q' "$a")"; done; log "\$${s}"; }

# run a command, honouring --dry-run
run() { log_cmd "$@"; is_dry && return 0; "$@"; }

# Tools that can be given as an explicit executable (VAR=/path/to/exe in the config file, written by install.sh).
# An explicit path beats everything else on PATH. Format: VAR:command
TOOL_VARS="SAMTOOLS_BIN:samtools NANOFILT_BIN:NanoFilt BLASTN_BIN:blastn BLASTDBCMD_BIN:blastdbcmd UPDATE_BLASTDB_BIN:update_blastdb.pl PORECHOP_BIN:porechop"

# config variable that sets the executable of a command ("" if there is none)
tool_var() { local p; for p in $TOOL_VARS; do [ "${p#*:}" = "$1" ] && { printf '%s' "${p%%:*}"; return 0; }; done; case "$1" in pod5) printf POD5_BIN;; dorado) printf DORADO_BIN;; esac; }

tool_hint() {  # how to fix a missing tool
  local v; v="$(tool_var "$1")"
  printf 'run ./install.sh (it downloads and installs it)'
  [ -n "$v" ] && printf ', or point to an existing one: %s=/path/to/%s in config/MEGANiseONT.conf' "$v" "$1"
}

need_tool() {
  command -v "$1" >/dev/null 2>&1 || die "required tool not found: $1  -  $(tool_hint "$(basename "$1")")  (MEGANiseONT check shows what is missing)"
}

# ---- configuration ------------------------------------------------------------
# precedence: built-in defaults < config file < command-line (--set / flags)
load_config() {
  local c
  CONFIG_USED=""
  for c in "${CONFIG:-}" "${MEGANISEONT_CONFIG:-}" "./MEGANiseONT.conf" \
           "$HOME/.config/MEGANiseONT/MEGANiseONT.conf" "$MEGANISEONT_HOME/config/MEGANiseONT.conf"; do
    if [ -n "$c" ] && [ -f "$c" ]; then
      # shellcheck disable=SC1090
      . "$c"
      CONFIG_USED="$c"
      return 0
    fi
  done
  return 0
}

set_defaults() {
  # --- general
  : "${THREADS:=$(nproc 2>/dev/null || echo 4)}"
  : "${FORCE:=0}"
  # --- basecalling
  : "${DORADO_BIN:=dorado}"
  : "${POD5_BIN:=pod5}"
  : "${DORADO_MODEL:=sup}"
  : "${DORADO_EXTRA:=}"                 # extra options for dorado basecaller / duplex
  : "${DORADO_DUPLEX_EXTRA:=}"          # extra options for dorado duplex only
  : "${DORADO_DUPLEX_RETRY_EXTRA=--batchsize 64}"   # if dorado duplex crashes (e.g. segmentation fault) it is run once more with these options added; empty = no retry
  : "${DORADO_DEMUX_EXTRA:=}"           # extra options for dorado demux
  : "${KIT_NAME:=}"                     # sequencing / barcoding kit of the run (e.g. SQK-NBD114-24)
  : "${MULTIPLEXED:=auto}"              # yes | no | auto (decided from the kit name)
  : "${POD5_INCLUDE_FAIL_SKIP:=0}"      # nested pod5 input: also analyse *_fail / *_skip folders
  : "${INCLUDE_UNCLASSIFIED:=0}"        # also run duplex on the unclassified reads
  : "${KEEP_INTERMEDIATE:=0}"           # keep simplex calls, demux BAMs and pod5 subsets
  # --- cleanreads (values from the original pipeline)
  : "${USE_PORECHOP:=1}"
  : "${MIN_Q:=20}"                      # minimum average read Q   (NanoFilt -q)
  : "${MIN_LEN:=1000}"                  # minimum read length      (NanoFilt -l)
  : "${MIN_GC:=0.01}"                   # GC filter                (NanoFilt --minGC / --maxGC)
  : "${MAX_GC:=0.99}"
  : "${CLEAN_POOL:=0}"
  # --- which reads go to BLAST (module meganise): a RANDOM 10 % by default; at most ONE of the three may be below 100.
  #     Choosing --best-q-percent or --longest-percent drops the random default; --all-reads uses every read.
  : "${BEST_Q_PERCENT:=100}"            # best x % by mean read quality (FASTQ input only)
  : "${LONGEST_PERCENT:=100}"           # longest x % of the reads        (FASTA or FASTQ)
  if [ -z "${RANDOM_PERCENT:-}" ]; then
    if awk -v b="$BEST_Q_PERCENT" -v l="$LONGEST_PERCENT" 'BEGIN{exit !(b<100 || l<100)}'; then RANDOM_PERCENT=100; else RANDOM_PERCENT=10; fi
  fi                                    # RANDOM_PERCENT: random x % of the reads (FASTA or FASTQ)
  : "${SUBSET_SEED:=1}"                 # seed of the random subset
  # --- blastn (inside module meganise)
  : "${BLAST_DB:=}"
  : "${BLAST_THREADS:=4}"
  : "${BLAST_MAX_TARGET_SEQS:=10}"
  : "${BLAST_EVALUE:=10e-30}"
  : "${BLAST_EXTRA:=}"
  # --- blast2rma / rma2info (inside module meganise)
  : "${MEGAN_DIR:=}"
  : "${MEGAN_BLAST_MODE:=BlastN}"
  : "${MEGAN_READS:=long}"            # long (default: long-read LCA) | short (naive LCA)
  : "${MEGAN_ASSIGN:=readCount}"      # what MEGAN counts per taxon: readCount (number of reads, default) | alignedBases (nucleotides)
  : "${MEGAN_READ_LEVEL:=0}"
  : "${MEGAN_SUMMARY:=1}"             # 1 = rma2info taxonomy summary per .rma6 (<sample>.summary.txt)
  : "${MEGAN_SUMMARY_ARGS:=-m -c2c Taxonomy -n true -s}"
  : "${MEGAN_TAXA_OPTION:=-s2t}"       # blast2rma option that receives acc2taxid.tsv (-a2t is its accession-to-taxonomy option)
  : "${MEGAN_IMPORT_ARGS:=}"
  export BEST_Q_PERCENT LONGEST_PERCENT RANDOM_PERCENT SUBSET_SEED
  export THREADS FORCE DORADO_BIN POD5_BIN DORADO_MODEL DORADO_EXTRA DORADO_DUPLEX_EXTRA DORADO_DUPLEX_RETRY_EXTRA DORADO_DEMUX_EXTRA KIT_NAME MULTIPLEXED \
         POD5_INCLUDE_FAIL_SKIP INCLUDE_UNCLASSIFIED KEEP_INTERMEDIATE USE_PORECHOP MIN_Q MIN_LEN MIN_GC MAX_GC CLEAN_POOL \
         BLAST_DB BLAST_THREADS BLAST_MAX_TARGET_SEQS BLAST_EVALUE BLAST_EXTRA MEGAN_DIR \
         MEGAN_BLAST_MODE MEGAN_READS MEGAN_ASSIGN MEGAN_READ_LEVEL MEGAN_SUMMARY MEGAN_SUMMARY_ARGS MEGAN_TAXA_OPTION MEGAN_IMPORT_ARGS
}

# put the installer-managed tools first on PATH (set by install.sh in the config file)
setup_path() {
  [ -n "${ENV_BIN:-}" ]    && [ -d "$ENV_BIN" ]       && PATH="$ENV_BIN:$PATH"
  [ -n "${DORADO_DIR:-}" ] && [ -d "$DORADO_DIR/bin" ] && PATH="$DORADO_DIR/bin:$PATH"
  # every tool the installer unpacked into <bundle>/tools/<name>/ (bin/ folder, or the folder itself)
  local t
  for t in "$MEGANISEONT_HOME"/tools/*/; do
    [ -d "$t" ] || continue
    if [ -d "${t}bin" ]; then PATH="${t}bin:$PATH"; else PATH="${t%/}:$PATH"; fi
  done
  # explicit executables from the config (SAMTOOLS_BIN, BLASTN_BIN, ...): a private folder of links that comes FIRST on PATH,
  # so exactly the chosen program is used and nothing else from its folder (e.g. /usr/bin) shadows the conda env
  local pair var cmd val
  for pair in $TOOL_VARS; do
    var="${pair%%:*}"; cmd="${pair#*:}"; val="${!var:-}"
    [ -n "$val" ] || continue
    case "$val" in */*) ;; *) continue;; esac          # a bare command name is looked up in PATH as usual
    if [ ! -x "$val" ]; then warn "$var=$val is not an executable file - ignored (PATH is searched for $cmd instead)"; continue; fi
    if [ -z "${ONT_SHIM_DIR:-}" ]; then
      ONT_SHIM_DIR="$(mktemp -d "${TMPDIR:-/tmp}/MEGANiseONT_bin.XXXXXX")" || { warn "cannot create a temporary folder - $var ignored"; continue; }
      trap 'rm -rf "$ONT_SHIM_DIR"' EXIT
    fi
    ln -sf "$val" "$ONT_SHIM_DIR/$cmd"
  done
  [ -z "${ONT_SHIM_DIR:-}" ] || PATH="$ONT_SHIM_DIR:$PATH"
  export PATH
}

# ---- sample naming helpers (used by cleanreads) -------------------------------------
# label_of FILE      SQK-NBD114-24_barcode01.bam -> SQK-NBD114-24_barcode01   (unsafe characters -> _)
label_of() {
  local b; b="$(basename "$1")"
  b="${b%.gz}"; b="${b%.bam}"; b="${b%.fastq}"; b="${b%.fq}"; b="${b%.duplex}"
  printf '%s' "${b//[^A-Za-z0-9_-]/_}"
}
# fasta_name_of LABEL   ...barcode03 -> BC03 ; anything else keeps its label
fasta_name_of() {
  local l="$1" n
  n="$(printf '%s\n' "$l" | sed -n 's/.*barcode\([0-9][0-9]*\).*/\1/p' | head -1)"
  if [ -n "$n" ]; then printf 'BC%s' "$n"; else printf '%s' "$l"; fi
}

# ---- kits ---------------------------------------------------------------------------
# kit_multiplexed KIT   prints yes | no | unknown
kit_multiplexed() {
  local k="${1^^}"
  case "$k" in
    *NBD*|*RBK*|*RAB*|*16S*|*PCB*|*MAB*|*PBK*|*PBC*|*LWB*|*RLB*|*RPB*|*BCS*) echo yes;;
    *LSK*|*RAD*|*ULK*|*DCS*|*PCS*|*RNA*|*APK*|*LRK*|*CS9*) echo no;;
    *) echo unknown;;
  esac
}

# ---- demultiplexing output -----------------------------------------------------------
# Newer Dorado versions write demultiplexed reads into a nested tree derived from the run information
# (experiment/sample/run/bam_pass/barcodeNN/...). flatten_demux_tree RAW OUT moves every BAM/FASTQ into
# OUT/<barcode>/ (one folder per barcode, directly under OUT) and removes RAW. Old flat output gives the same.
flatten_demux_tree() {
  local raw="$1" out="$2" f base parent name dest n moved=0
  mkdir -p "$out"
  while IFS= read -r -d '' f; do
    base="$(basename "$f")"; parent="$(basename "$(dirname "$f")")"
    case "$parent" in
      "$(basename "$raw")"|bam_pass|bam_fail|bam_skip|bam|fastq_pass|fastq_fail|fastq|pass|fail) name="";;
      *) name="$parent";;
    esac
    if [ -z "$name" ]; then
      case "$base" in
        unclassified*) name=unclassified;;
        *) name="$(printf '%s' "$base" | sed -n 's/.*\(barcode[0-9][0-9]*\).*/\1/p' | head -1)"
           [ -n "$name" ] || name="${base%%.*}";;
      esac
    fi
    name="${name//[^A-Za-z0-9_-]/_}"
    mkdir -p "$out/$name"
    dest="$out/$name/$base"; n=1
    while [ -e "$dest" ]; do dest="$out/$name/${base%%.*}.$n.${base#*.}"; n=$((n + 1)); done
    mv "$f" "$dest"; moved=$((moved + 1))
  done < <(find "$raw" -type f \( -name '*.bam' -o -name '*.fastq' -o -name '*.fastq.gz' -o -name '*.fq' -o -name '*.fq.gz' \) -print0 | sort -z)
  rm -rf "$raw"
  [ "$moved" -gt 0 ]
}

# ---- which reads go to BLAST --------------------------------------------------------------------------------------
# validate_subset  -> dies unless at most one of BEST_Q_PERCENT / LONGEST_PERCENT / RANDOM_PERCENT is below 100
validate_subset() {
  local n=0 v
  for v in BEST_Q_PERCENT LONGEST_PERCENT RANDOM_PERCENT; do
    [[ "${!v}" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "$v must be a number between 0 and 100 (got '${!v}')"
    awk -v x="${!v}" 'BEGIN{exit !(x>0 && x<=100)}' || die "$v must be > 0 and <= 100 (got '${!v}')"
    awk -v x="${!v}" 'BEGIN{exit !(x<100)}' && n=$((n+1))
  done
  [ "$n" -le 1 ] || die "choose only ONE subset: --best-q-percent, --longest-percent or --random-percent (more than one is below 100)"
  return 0
}
# subset_label  -> "all reads" | "best 20 % (quality)" | ...
subset_label() {
  if awk -v x="$BEST_Q_PERCENT" 'BEGIN{exit !(x<100)}'; then echo "best $BEST_Q_PERCENT % by quality"
  elif awk -v x="$LONGEST_PERCENT" 'BEGIN{exit !(x<100)}'; then echo "longest $LONGEST_PERCENT %"
  elif awk -v x="$RANDOM_PERCENT" 'BEGIN{exit !(x<100)}'; then echo "random $RANDOM_PERCENT % (seed $SUBSET_SEED)"
  else echo "all reads"; fi
}
# make_query_fasta IN OUT   FASTA/FASTQ (.gz ok) -> FASTA with all reads or the chosen subset
make_query_fasta() {
  local in="$1" out="$2" mode=all pct=100 isfq=0 tmp
  case "$in" in *.fastq|*.fq|*.fastq.gz|*.fq.gz) isfq=1;; esac
  if awk -v x="$BEST_Q_PERCENT" 'BEGIN{exit !(x<100)}'; then
    [ "$isfq" = 1 ] || die "$(basename "$in"): the best-quality subset needs FASTQ input (a FASTA file has no quality values); use --longest-percent / --random-percent, or give the clean FASTQ"
    need_tool perl
    perl -Mthreads -Mthreads::shared -e1 2>/dev/null || die "your perl was built without threads support (needed by select_high_quality_ont_reads.pl)"
    tmp="$in"
    case "$in" in *.gz) tmp="$out.fastq.tmp"; gzip -dc "$in" > "$tmp";; esac
    perl "$LIB/select_high_quality_ont_reads.pl" --input "$tmp" --output "$out.part" --percent "$BEST_Q_PERCENT" --format fasta --threads "$THREADS"
    [ "$tmp" = "$in" ] || rm -f "$tmp"
    mv "$out.part" "$out"; return 0
  elif awk -v x="$LONGEST_PERCENT" 'BEGIN{exit !(x<100)}'; then mode=longest; pct="$LONGEST_PERCENT"
  elif awk -v x="$RANDOM_PERCENT" 'BEGIN{exit !(x<100)}'; then mode=random; pct="$RANDOM_PERCENT"; fi
  need_tool python3
  python3 -I "$LIB/subset_reads.py" --in "$in" --out "$out.part" --mode "$mode" --percent "$pct" --seed "$SUBSET_SEED" >/dev/null
  mv "$out.part" "$out"
}
