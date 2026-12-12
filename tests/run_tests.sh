#!/usr/bin/env bash
# Plumbing test for MEGANiseONT WITHOUT a GPU, real data or the real tools.
# Uses tiny stand-in programs (tests/mock_bin) that imitate dorado, pod5, samtools, porechop, NanoFilt,
# blastn, blastdbcmd, blast2rma and rma2info, then checks file naming, resume behaviour, the pipelines,
# the 10 % random default and the read-count check.
# It does NOT test the real tools - run `MEGANiseONT check` and a small real dataset for that.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
B="$HERE/../bin/MEGANiseONT"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
mkdir -p "$T/megan/tools"
cp "$HERE/mock_bin/blast2rma" "$HERE/mock_bin/rma2info" "$T/megan/tools/"
chmod +x "$T/megan/tools/"*
python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$T/pod5"                  # barcoded run: barcodes 01 03 05 07
python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$T/pod5_plain" nobarcode  # same reads, no barcodes
cat > "$T/test.conf" <<CONF
ENV_BIN=$HERE/mock_bin
MEGAN_DIR=$T/megan
BLAST_DB=$T/nt
THREADS=2
CONF
export MOCK_BLAST_ARGS="$T/blast_args.txt" MOCK_ARGLOG="$T/b2r_args.txt"
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
t() { local d="$1"; shift; if "$@" >"$T/last.log" 2>&1; then ok "$d"; else bad "$d"; sed 's/^/        /' "$T/last.log" | tail -15; fi; }
has() { [ -s "$1" ] && ok "exists: ${1#"$T"/}" || bad "missing: ${1#"$T"/}"; }
nfa() { grep -c '^>' "$1"; }
nfq() { echo $(( $(wc -l < "$1") / 4 )); }
pct() { local e=$(( ($1 * $2 + 50) / 100 )); [ "$e" -ge 1 ] || e=1; echo "$e"; }   # same rounding as subset_reads.py
C="-c $T/test.conf"; K="--kit SQK-NBD114-24"

echo "-- check / listing"
t "check passes (everything)"        "$B" check $K $C
t "check one pipeline"               "$B" check cleanreads-meganise $K $C
t "check meganise"                   "$B" check meganise $C
[ "$("$B" workflows | wc -l)" = 2 ] && ok "2 pipelines listed" || bad "expected 2 pipelines"
"$B" --help | grep -qi "flye\|blastNphy" && bad "help still mentions removed modules" || ok "no flye / blastNphy in this package"

echo "-- pipeline 1: basecalling-cleanreads-meganise, multiplexing kit"
t "dry run"                          "$B" basecalling-cleanreads-meganise -i "$T/pod5" -o "$T/dry" $K $C --dry-run
t "full run"                         "$B" basecalling-cleanreads-meganise -i "$T/pod5" -o "$T/w1" -n demo $K $C
O="$T/w1"
for b in 01 03 05 07; do has "$O/01_basecalling/duplex/barcode$b.duplex.bam"; done
[ ! -e "$O/01_basecalling/duplex/unclassified.duplex.bam" ] && ok "unclassified left out of duplex" || bad "unclassified duplex"
has "$O/01_basecalling/counts/duplex_counts.tsv"
awk -F'\t' 'NR>1 && $2==$3+$4+$5+$6 {n++} END{exit !(n==4)}' "$O/01_basecalling/counts/duplex_counts.tsv" && ok "counts add up (4 barcodes)" || bad "counts do not add up"
grep -q "^barcode05	6	0	6	0" "$O/01_basecalling/counts/duplex_counts.tsv" && ok "barcode05: only simplex parents counted" || bad "barcode05 counts"
[ ! -d "$O/01_basecalling/intermediate" ] && ok "simplex/demux/pod5-subset intermediates removed" || bad "intermediates kept"
for f in fastq/barcode01.clean.fastq fastq/barcode03.clean.fastq fastq/barcode07.clean.fastq fasta/BC01.fasta fasta/BC03.fasta fasta/BC07.fasta \
         cleanreads_report.tsv cleanreads_report.html sample_map.tsv; do has "$O/02_cleanreads/$f"; done
[ ! -e "$O/02_cleanreads/fasta/BC05.fasta" ] && grep -q barcode05 "$O/02_cleanreads/skipped_samples.txt" && ok "barcode05 (only parents) skipped and listed" || bad "barcode05 handling"
grep -q "dorado demux --kit-name SQK-NBD114-24" "$O/logs/cleanreads.log" && ok "multiplexed: dorado demux run again per barcode" || bad "no re-demux"
for st in input remove_simplex_parents trim_adapters_barcodes porechop min_avg_Q_20 min_length_1000 GC_0.01_0.99; do
  grep -q "^barcode01	$st	" "$O/02_cleanreads/cleanreads_report.tsv" && ok "  report step: $st" || bad "  report lacks step $st"
done
M="$O/03_meganise"
has "$M/blast_xml/BC01.fasta-10-10e30-nt.xml"; has "$M/BC01.fasta-10-10e30-nt.rma6"; has "$M/BC01.fasta-10-10e30-nt.summary.txt"
grep -q -- "-num_threads 4" "$T/blast_args.txt" && ok "blast threads default 4" || bad "blast threads default"
grep -q -- "-max_target_seqs 10 .*-evalue 10e-30" "$T/blast_args.txt" && ok "blastn options as in the original runBlastn.sh" || bad "blastn options"
grep -q "PASS" "$M"/*.csv && ok "MEGAN count check: PASS" || bad "MEGAN count check"
echo "-- 10 % random reads by default"
for b in 01 03 07; do
  n_all=$(nfq "$O/02_cleanreads/fastq/barcode$b.clean.fastq"); n_use=$(nfa "$M/blast_xml/fasta/BC$b.fasta")
  [ "$n_use" = "$(pct "$n_all" 10)" ] && ok "BC$b: $n_use of $n_all clean reads blasted (10 %)" || bad "BC$b: $n_use of $n_all reads, expected $(pct "$n_all" 10)"
  [ "$(nfa "$O/02_cleanreads/fasta/BC$b.fasta")" = "$n_all" ] && ok "  cleanreads FASTA still holds all clean reads" || bad "  cleanreads FASTA is not complete"
done
grep -q "reads used : random 10 % (seed 1)" "$O/logs/meganise.log" && ok "log says: random 10 % (seed 1)" || bad "log lacks the subset"
grep -q -- "-s2t $M/acc2taxid.tsv" "$T/b2r_args.txt" && ok "blast2rma got  -s2t acc2taxid.tsv" || bad "no -s2t"
grep -q -- "-lg -alg longReads -ram readCount" "$T/b2r_args.txt" && ok "long-read LCA is the default and MEGAN counts READS (-ram readCount)" || bad "default read options: $(head -1 "$T/b2r_args.txt")"
! grep -q alignedBases "$T/b2r_args.txt" && ok "  no aligned-bases (nucleotide) counting by default" || bad "alignedBases used by default"
grep -q -- "-c2c Taxonomy -n true -s" "$M/BC01.fasta-10-10e30-nt.summary.txt" && ok "rma2info summary: -m -c2c Taxonomy -n true -s" || bad "summary args"
t "rerun skips finished modules"     "$B" basecalling-cleanreads-meganise -i "$T/pod5" -o "$O" -n demo $K $C
grep -q "meganise already completed" "$T/last.log" && ok "  (all three skipped)" || bad "rerun did not skip"
rm -f "$O"/.done_*
t "rerun inside modules resumes"     "$B" basecalling-cleanreads-meganise -i "$T/pod5" -o "$O" -n demo $K $C
grep -q "already present in .* skipping basecalling" "$T/last.log" && ok "  (basecalling not repeated)" || bad "basecalling repeated"
grep -q "already complete - skipping BLAST" "$T/last.log" && ok "  (BLAST not repeated)" || bad "BLAST repeated"
t "'all' is an alias of pipeline 1"  "$B" all -i "$T/pod5" -o "$O" -n demo $K $C

echo "-- pipeline 1 with a NON-multiplexing kit (duplex on the whole run)"
t "run"                              "$B" basecalling-cleanreads-meganise -i "$T/pod5_plain" -o "$T/w1b" -n plain --kit SQK-LSK114 $C
P="$T/w1b"
has "$P/01_basecalling/duplex/plain.duplex.bam"; has "$P/01_basecalling/counts/duplex_counts.tsv"
[ "$(ls "$P/01_basecalling/duplex" | wc -l)" = 1 ] && ok "one duplex BAM for the whole run" || bad "expected one duplex BAM"
grep -q "dorado trim --sequencing-kit SQK-LSK114 --no-trim-primers" "$P/logs/cleanreads.log" && ok "dorado trim --no-trim-primers used" || bad "no dorado trim"
! grep -q "dorado demux" "$P/logs/cleanreads.log" && ok "no demux for a non-multiplexing kit" || bad "demux ran"
has "$P/02_cleanreads/fasta/plain.fasta"; has "$P/03_meganise/plain.fasta-10-10e30-nt.rma6"

echo "-- pipeline 2: cleanreads-meganise"
t "duplex BAM folder (-i = folder)"  "$B" cleanreads-meganise -i "$O/01_basecalling/duplex" -o "$T/w2a" $K $C
has "$T/w2a/03_meganise/BC03.fasta-10-10e30-nt.rma6"
t "ONE BAM file"                     "$B" cleanreads-meganise -i "$O/01_basecalling/duplex/barcode01.duplex.bam" -o "$T/w2b" $K $C
has "$T/w2b/02_cleanreads/fasta/BC01.fasta"; has "$T/w2b/03_meganise/BC01.fasta-10-10e30-nt.rma6"
R="$T/tree"; mkdir -p "$R/runA/barcode01" "$R/runA/barcode03" "$R/runA/unclassified" "$R/runA/bam_fail/barcode01"
cp "$O/01_basecalling/duplex/barcode01.duplex.bam" "$R/runA/barcode01/"; cp "$O/01_basecalling/duplex/barcode03.duplex.bam" "$R/runA/barcode03/"
cp "$O/01_basecalling/duplex/barcode01.duplex.bam" "$R/runA/unclassified/"; cp "$O/01_basecalling/duplex/barcode01.duplex.bam" "$R/runA/bam_fail/barcode01/"
t "nested folders of BAMs"           "$B" cleanreads -i "$R" -o "$T/w2c" $K $C
[ "$(ls "$T/w2c/02_cleanreads/fasta" | wc -l)" = 2 ] && ok "  one sample per barcode folder; unclassified and *_fail left out" || bad "nested samples: $(ls "$T/w2c/02_cleanreads/fasta")"
mkdir -p "$T/fq"; cp "$P/02_cleanreads/fastq/plain.clean.fastq" "$T/fq/sampleX.fastq"; gzip -c "$P/02_cleanreads/fastq/plain.clean.fastq" > "$T/fq/sampleY.fastq.gz"
t "FASTQ files (plain + .gz), non-multiplexing kit" "$B" cleanreads-meganise -i "$T/fq" -o "$T/w2d" --kit SQK-LSK114 $C
has "$T/w2d/02_cleanreads/fasta/sampleX.fasta"; has "$T/w2d/03_meganise/sampleY.fasta-10-10e30-nt.rma6"
grep -q "dorado trim --sequencing-kit SQK-LSK114" "$T/w2d/logs/cleanreads.log" && ok "  dorado trim applied to FASTQ" || bad "FASTQ not trimmed"

echo "-- every module on its own"
S="$T/solo"
t "basecalling"                      "$B" basecalling -i "$T/pod5" -o "$S" -n solo $K $C
[ -s "$S/01_basecalling/duplex/barcode01.duplex.bam" ] && [ ! -d "$S/02_cleanreads" ] && ok "  only basecalling output created" || bad "basecalling alone"
t "cleanreads (input found in outdir)" "$B" cleanreads -o "$S" -n solo $K $C
has "$S/02_cleanreads/fasta/BC01.fasta"; [ ! -d "$S/03_meganise" ] && ok "  stops after cleanreads" || bad "cleanreads alone ran meganise"
t "meganise (reads found in outdir)" "$B" meganise -o "$S" -n solo $C
has "$S/03_meganise/BC01.fasta-10-10e30-nt.rma6"
t "meganise: FASTA folder"           "$B" meganise -i "$O/02_cleanreads/fasta" -o "$T/m1" $C
has "$T/m1/03_meganise/BC07.fasta-10-10e30-nt.rma6"
t "meganise: FASTQ folder (converted to FASTA)" "$B" meganise -i "$O/02_cleanreads/fastq" -o "$T/m2" $C
has "$T/m2/03_meganise/blast_xml/fasta/BC01.fasta"; has "$T/m2/03_meganise/BC01.fasta-10-10e30-nt.rma6"
grep -q "PASS" "$T"/m2/03_meganise/*.csv && ok "  count check against the converted FASTA: PASS" || bad "converted FASTA count check"
t "meganise: ONE FASTQ file"         "$B" meganise -i "$O/02_cleanreads/fastq/barcode03.clean.fastq" -o "$T/m3" $C
has "$T/m3/03_meganise/BC03.fasta-10-10e30-nt.rma6"
t "meganise: ONE FASTA file"         "$B" meganise -i "$O/02_cleanreads/fasta/BC07.fasta" -o "$T/m4" $C
[ "$(ls "$T"/m4/03_meganise/*.rma6 | wc -l)" = 1 ] && ok "  only that file imported" || bad "single fasta"
t "meganise: --blast-db / --blast-threads" "$B" meganise -i "$O/02_cleanreads/fasta/BC01.fasta" -o "$T/m5" --blast-db "$T/ntx" --blast-threads 7 $C
grep -q -- "-num_threads 7" "$T/blast_args.txt" && ok "  blast threads option" || bad "blast threads option"
grep -v '^BLAST_DB=' "$T/test.conf" > "$T/test_nodb.conf"
if "$B" meganise -i "$O/02_cleanreads/fasta" -o "$T/m6" -c "$T/test_nodb.conf" >"$T/last.log" 2>&1; then bad "meganise without a BLAST db should fail"; else grep -q "BLAST_DB .*not set" "$T/last.log" && ok "meganise without --blast-db -> clear message" || bad "no-db message"; fi

echo "-- MEGAN: taxonomy from the BLAST database (acc2taxid.tsv, blast2rma -s2t) and rma2info summary"
t "all reads, so every mock accession occurs" "$B" meganise -i "$O/02_cleanreads/fasta" -o "$T/tx" --all-reads $C
A="$T/tx/03_meganise/acc2taxid.tsv"; has "$A"
awk -F'\t' 'NF!=2 || $2 !~ /^[0-9]+$/ {exit 1}' "$A" && ok "acc2taxid.tsv: two tab-separated columns, TaxID numeric, no header" || bad "acc2taxid.tsv format: $(head -3 "$A")"
grep -qP '^MK000001\t1001$' "$A" && grep -qP '^MK000001\.1\t1001$' "$A" && ok "  accession with and without version" || bad "accession spellings: $(head -6 "$A" | tr '\t' ' ' | tr '\n' ';')"
! grep -q ZZ999999 "$A" && ok "  accession missing from the database is left out" || bad "ZZ999999 in table"
grep -q "without a TaxID" "$T/tx/logs/meganise.log" && ok "  accessions without TaxID are reported" || bad "no TaxID report"
! grep -q -- "-mdb\|-a2t" "$T/b2r_args.txt" && ok "no mapping db (-mdb) / -a2t used" || bad "mapping db option still passed"
t "--set MEGAN_TAXA_OPTION=-a2t"     "$B" meganise -i "$O/02_cleanreads/fasta/BC01.fasta" -o "$T/mg_a2t" --set MEGAN_TAXA_OPTION=-a2t $C
grep -q -- "-a2t $T/mg_a2t/03_meganise/acc2taxid.tsv" "$T/b2r_args.txt" && ok "  taxa option is configurable" || bad "taxa option"
t "MEGAN_ASSIGN=alignedBases is possible" "$B" meganise -i "$O/02_cleanreads/fasta/BC01.fasta" -o "$T/mg_ab" --set MEGAN_ASSIGN=alignedBases $C
grep -q -- "-ram alignedBases" "$T/b2r_args.txt" && ok "  nucleotide counting only on request" || bad "alignedBases option"
t "MEGAN_READS=short -> naive LCA" "$B" meganise -i "$O/02_cleanreads/fasta/BC01.fasta" -o "$T/mg_sh" --set MEGAN_READS=short $C
grep -q -- "-alg naive -ram readCount" "$T/b2r_args.txt" && ok "  short reads: naive LCA, read counts" || bad "short preset"
t "--set MEGAN_SUMMARY=0"            "$B" meganise -i "$O/02_cleanreads/fasta/BC01.fasta" -o "$T/mg_nosum" --set MEGAN_SUMMARY=0 $C
ls "$T"/mg_nosum/03_meganise/*.summary.txt >/dev/null 2>&1 && bad "summary written although MEGAN_SUMMARY=0" || ok "  MEGAN_SUMMARY=0 -> no summary"
SUM="$M/BC01.fasta-10-10e30-nt.summary.txt"; rm -f "$SUM"
t "rerun: finished import skipped, missing summary is created" "$B" meganise -i "$O/02_cleanreads/fasta" -o "$O" $C
[ -s "$SUM" ] && ok "  summary recreated without re-importing" || bad "summary not recreated"
MOCK_RMA2INFO_FAIL=1 "$B" meganise -i "$O/02_cleanreads/fasta/BC01.fasta" -o "$T/mg_sumfail" $C >"$T/last.log" 2>&1 && grep -q "rma2info summary failed" "$T/last.log" && ok "  failing summary is reported but does not fail the import" || bad "summary failure handling: $(tail -3 "$T/last.log")"

echo "-- which reads meganise uses: random 10 % by default, others on request"
F1="$O/02_cleanreads/fasta"; Q1="$O/02_cleanreads/fastq"
n_all=$(nfa "$F1/BC01.fasta")
t "--all-reads"                      "$B" meganise -i "$F1" -o "$T/s0" --all-reads $C
[ "$(nfa "$T/s0/03_meganise/blast_xml/fasta/BC01.fasta")" = "$n_all" ] && ok "  every read used ($n_all)" || bad "--all-reads"
t "--random-percent 50 (seeded)"     "$B" meganise -i "$F1" -o "$T/s2" --random-percent 50 --seed 7 $C
t "  same seed again"                "$B" meganise -i "$F1" -o "$T/s2b" --random-percent 50 --seed 7 $C
cmp -s "$T/s2/03_meganise/blast_xml/fasta/BC01.fasta" "$T/s2b/03_meganise/blast_xml/fasta/BC01.fasta" && ok "  random subset is reproducible" || bad "random subset differs for the same seed"
[ "$(nfa "$T/s2/03_meganise/blast_xml/fasta/BC01.fasta")" = "$(pct "$n_all" 50)" ] && ok "  random 50 %: $(pct "$n_all" 50) reads" || bad "random subset size"
t "--longest-percent 50 (random default switched off)" "$B" meganise -i "$F1" -o "$T/s1" --longest-percent 50 $C
n_sub=$(nfa "$T/s1/03_meganise/blast_xml/fasta/BC01.fasta")
[ "$n_sub" = "$(pct "$n_all" 50)" ] && ok "  longest 50 %: $n_sub of $n_all reads" || bad "longest subset size: $n_sub of $n_all"
python3 - "$F1/BC01.fasta" "$T/s1/03_meganise/blast_xml/fasta/BC01.fasta" <<'PY' && ok "  they really are the longest reads" || bad "longest subset content"
import sys
def rd(p):
    d, k = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): k = l[1:]; d[k] = ""
        else: d[k] += l
    return d
a, b = rd(sys.argv[1]), rd(sys.argv[2])
assert set(b) <= set(a)
assert min(len(a[k]) for k in b) >= max((len(a[k]) for k in a if k not in b), default=0)
PY
t "FASTQ + --best-q-percent 50"      "$B" meganise -i "$Q1" -o "$T/s3" --best-q-percent 50 $C
[ "$(nfa "$T/s3/03_meganise/blast_xml/fasta/BC01.fasta")" = "$(pct "$n_all" 50)" ] && ok "  best-quality 50 %" || bad "best-q subset size"
if "$B" meganise -i "$F1" -o "$T/s4" --best-q-percent 50 $C >"$T/last.log" 2>&1; then bad "best-Q on FASTA should fail"; else grep -q "needs FASTQ" "$T/last.log" && ok "best-Q % on FASTA input -> clear message" || bad "best-Q message"; fi
if "$B" meganise -i "$F1" -o "$T/s5" --longest-percent 50 --random-percent 50 $C >"$T/last.log" 2>&1; then bad "two subsets should fail"; else grep -q "only ONE subset" "$T/last.log" && ok "two subsets at once -> refused" || bad "two-subset message"; fi
t "longest % on FASTQ input too"     "$B" meganise -i "$Q1" -o "$T/s6" --longest-percent 50 $C
t "pipeline: --best-q-percent makes meganise read the clean FASTQ" "$B" cleanreads-meganise -i "$O/01_basecalling/duplex" -o "$T/s7" $K --best-q-percent 50 $C
[ "$(nfa "$T/s7/03_meganise/blast_xml/fasta/BC01.fasta")" = "$(pct "$n_all" 50)" ] && ok "  subset applied" || bad "pipeline best-q"
grep -q "PASS" "$T"/s7/03_meganise/*.csv && ok "  MEGAN count check against the subset: PASS" || bad "MEGAN check with subset"
t "changed subset on the same output folder redoes BLAST and MEGAN" "$B" meganise -i "$F1" -o "$T/s1" --longest-percent 25 $C
grep -q "blastn: " "$T/last.log" && grep -q "blast2rma\|PASS" "$T/last.log" && ok "  stale XML and .rma6 were not reused" || bad "stale XML/rma6 reused"
[ "$(cat "$T"/s1/03_meganise/megan_batch_summary_*.csv | grep -c PASS)" -ge 1 ] && ok "  new .rma6 passes the count check" || bad "count check after changed subset"

echo "-- nested pod5 folders: one analysis per folder, paths kept in the output"
N="$T/nested"; for d in "runA/sample1" "runA/sample2" "runB" "runC/x/y/z" "runA/pod5_fail" ".hidden"; do python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$N/$d"; done
python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$N/runB/b2"
t "workflow on a parent folder"      "$B" basecalling-cleanreads-meganise -i "$N" -o "$T/nres" -n lab $K $C
for u in runA/sample1 runA/sample2 runB runB/b2 runC/x/y/z; do has "$T/nres/$u/02_cleanreads/cleanreads_report.tsv"; ls "$T/nres/$u/03_meganise/"*.rma6 >/dev/null 2>&1 && ok "    $u: .rma6 made" || bad "$u: no .rma6"; done
[ ! -e "$T/nres/runA/pod5_fail" ] && [ ! -e "$T/nres/.hidden" ] && ok "  *_fail and hidden folders left out" || bad "fail/hidden folder analysed"
[ ! -e "$T/nres/01_basecalling" ] && ok "  nothing written to the top of the output folder" || bad "top-level output present"
has "$T/nres/unit_map.tsv"
[ "$(awk -F'\t' 'NR>1' "$T/nres/unit_map.tsv" | wc -l)" = 5 ] && awk -F'\t' 'NR>1 && $5!="ok"{exit 1}' "$T/nres/unit_map.tsv" && ok "  unit_map.tsv: 5 folders, all ok" || bad "unit_map.tsv: $(cat "$T/nres/unit_map.tsv")"
grep -q "^runC/x/y/z	$N/runC/x/y/z	" "$T/nres/unit_map.tsv" && ok "  unit_map.tsv links the output path to the input path" || bad "unit_map row"
[ "$(cat "$T/nres/runC/x/y/z/input_path.txt")" = "$N/runC/x/y/z" ] && ok "  input_path.txt in every result folder" || bad "input_path.txt"
has "$T/nres/runA/sample1/01_basecalling/duplex/barcode01.duplex.bam"
t "rerun skips what is finished"     "$B" basecalling-cleanreads-meganise -i "$N" -o "$T/nres" -n lab $K $C
grep -c "already completed" "$T/last.log" | grep -qx 15 && ok "  (all 5 folders x 3 modules skipped)" || bad "rerun did not skip: $(grep -c 'already completed' "$T/last.log")"
if MOCK_DUPLEX_CRASH="runC" "$B" basecalling-cleanreads-meganise -i "$N" -o "$T/nfail" $K $C >"$T/last.log" 2>&1; then bad "a failing folder should give a non-zero exit"; else ok "a failing folder -> non-zero exit"; fi
grep -q "^runC/x/y/z	.*	FAILED$" "$T/nfail/unit_map.tsv" && grep -q "^runB	.*	ok$" "$T/nfail/unit_map.tsv" && ok "  failed folder marked, the others finished" || bad "unit_map after failure: $(cat "$T/nfail/unit_map.tsv")"
N2="$T/plainnest"; for d in "p1/a" "p2"; do python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$N2/$d" nobarcode; done
t "non-barcoded kit, two folders"    "$B" basecalling-cleanreads-meganise -i "$N2" -o "$T/n2res" -n lab --kit SQK-LSK114 $C
has "$T/n2res/p1/a/01_basecalling/duplex/lab_p1_a.duplex.bam"; has "$T/n2res/p2/01_basecalling/duplex/lab_p2.duplex.bam"
t "dry run on a parent folder"       "$B" basecalling-cleanreads-meganise -i "$N" -o "$T/ndry" $K $C --dry-run
N1="$T/single"; python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$N1/deep/er/pod5" nobarcode
t "ONE pod5 folder deep inside -> flat output"  "$B" basecalling -i "$N1" -o "$T/sres" -n one --kit SQK-LSK114 $C
has "$T/sres/01_basecalling/duplex/one.duplex.bam"; [ "$(cat "$T/sres/input_path.txt")" = "$N1/deep/er/pod5" ] && ok "  input_path.txt names the folder that was used" || bad "single input_path"
mkdir -p "$T/nopod"; if "$B" basecalling -i "$T/nopod" -o "$T/np2" $K $C >"$T/last.log" 2>&1; then bad "no pod5 anywhere should fail"; else grep -q "no .pod5 files found" "$T/last.log" && ok "no pod5 anywhere -> clear message" || bad "no-pod5 message"; fi

echo "-- option syntax"
t "--kit=VALUE form accepted"        "$B" basecalling -i "$T/pod5_plain" -o "$T/eq" --kit=SQK-LSK114 $C
has "$T/eq/01_basecalling/duplex/eq.duplex.bam"
if "$B" basecalling -i "$T/pod5_plain" -o "$T/eq2" --keep-intermediate SQK-LSK114 $C >"$T/last.log" 2>&1; then bad "stray kit name should fail"; else grep -q "a kit name must follow --kit" "$T/last.log" && ok "stray kit name -> hint about --kit" || bad "stray kit hint"; fi

echo "-- kit handling and errors"
if "$B" basecalling -i "$T/pod5" -o "$T/e1" $C </dev/null >"$T/last.log" 2>&1; then bad "no kit should fail"; else grep -q "no sequencing kit" "$T/last.log" && ok "missing kit -> clear message" || bad "kit message"; fi
if "$B" basecalling -i "$T/pod5" -o "$T/e2" --kit SQK-XYZ999 $C </dev/null >"$T/last.log" 2>&1; then bad "unknown kit should fail non-interactively"; else grep -q "unknown kit.*--multiplexed" "$T/last.log" && ok "unknown kit -> asks for --multiplexed yes|no" || bad "unknown kit message"; fi
t "unknown kit + --multiplexed yes"  "$B" basecalling -i "$T/pod5" -o "$T/e3" --kit SQK-XYZ999 --multiplexed yes $C
has "$T/e3/01_basecalling/duplex/barcode01.duplex.bam"
t "--keep-intermediate keeps simplex/demux/pod5 subsets" "$B" basecalling -i "$T/pod5" -o "$T/e4" --kit SQK-NBD114-24 --keep-intermediate $C
[ -s "$T/e4/01_basecalling/intermediate/simplex/calls.bam" ] && ok "  intermediates kept" || bad "keep-intermediate"
t "--include-unclassified"           "$B" basecalling -i "$T/pod5" -o "$T/e5" --kit SQK-NBD114-24 --include-unclassified $C
echo "-- dorado duplex crashes (e.g. segmentation fault)"
export MOCK_DUPLEX_ARGS="$T/duplex_args.txt" MOCK_DUPLEX_MARK="$T/mockmark"; : > "$MOCK_DUPLEX_ARGS"
MOCK_DUPLEX_CRASH="barcode03:smallbatch" "$B" basecalling -i "$T/pod5" -o "$T/c1" $K $C >"$T/last.log" 2>&1 && ok "a crash that a smaller batch size cures: run completes" || { bad "retry run"; tail -8 "$T/last.log"; }
has "$T/c1/01_basecalling/duplex/barcode03.duplex.bam"
grep -q "\[barcode03\] dorado duplex crashed (exit 139) - trying once more with: --batchsize 64" "$T/last.log" && ok "  crash reported (exit 139) and retried with --batchsize 64" || bad "retry message: $(grep -i crash "$T/last.log")"
grep -q -- "--batchsize 64" "$MOCK_DUPLEX_ARGS" && [ "$(grep -c -- "--batchsize" "$MOCK_DUPLEX_ARGS")" = 1 ] && ok "  only the retry carries --batchsize" || bad "duplex args: $(cat "$MOCK_DUPLEX_ARGS")"
has "$T/c1/01_basecalling/logs/dorado_duplex_barcode03.log"
ls "$T"/c1/01_basecalling/duplex/*.part >/dev/null 2>&1 && bad ".part file left behind" || ok "  no half-written .part files"
rm -f "$T"/mockmark.*
if MOCK_DUPLEX_CRASH="barcode03" "$B" basecalling -i "$T/pod5" -o "$T/c2" $K $C >"$T/last.log" 2>&1; then bad "a barcode that always crashes should end with an error"; else ok "a barcode that always crashes -> non-zero exit"; fi
grep -q "dorado duplex did not work for: barcode03" "$T/last.log" && ok "  the failed barcode is named" || bad "failed barcode not named: $(tail -5 "$T/last.log")"
has "$T/c2/01_basecalling/duplex/barcode01.duplex.bam"; has "$T/c2/01_basecalling/duplex/barcode07.duplex.bam"
[ ! -e "$T/c2/01_basecalling/duplex/barcode03.duplex.bam" ] && ok "  the other barcodes finished, the failed one has no BAM" || bad "failed barcode has a BAM"
grep -q "about to crash" "$T/c2/01_basecalling/logs/dorado_duplex_barcode03.log" && ok "  dorado's messages are in logs/dorado_duplex_barcode03.log" || bad "dorado log"
[ -d "$T/c2/01_basecalling/intermediate/pod5_by_barcode/barcode03" ] && ok "  pod5 subset of the failed barcode kept for debugging" || bad "pod5 subset removed"
rm -f "$T"/mockmark.*
"$B" basecalling -i "$T/pod5" -o "$T/c2" $K $C >"$T/last.log" 2>&1 && has "$T/c2/01_basecalling/duplex/barcode03.duplex.bam" && ok "  rerun of the same command finishes only the failed barcode" || { bad "rerun after crash"; tail -6 "$T/last.log"; }
grep -q "barcode01\] duplex BAM already exists - keeping" "$T/last.log" && [ ! -d "$T/c2/01_basecalling/intermediate" ] && ok "  finished barcodes kept; intermediates removed after success" || bad "rerun details"
rm -f "$T"/mockmark.*
if MOCK_DUPLEX_CRASH="plain" "$B" basecalling -i "$T/pod5_plain" -o "$T/c3" --kit SQK-LSK114 $C >"$T/last.log" 2>&1; then bad "non-multiplexed crash should fail"; else grep -q "dorado duplex failed for the whole run" "$T/last.log" && ok "non-multiplexed run: crash -> clear error with the log name" || bad "non-multiplexed crash message"; fi
rm -f "$T"/mockmark.*
MOCK_DUPLEX_CRASH="barcode03:once" "$B" basecalling -i "$T/pod5" -o "$T/c4" $K --set DORADO_DUPLEX_RETRY_EXTRA= $C >"$T/last.log" 2>&1 && bad "retry switched off: crash should fail" || ok "DORADO_DUPLEX_RETRY_EXTRA empty -> no retry"
unset MOCK_DUPLEX_ARGS MOCK_DUPLEX_MARK; rm -f "$T"/mockmark.*

echo "-- explicit tool paths (SAMTOOLS_BIN, ... in the config) and missing-tool messages"
mkdir -p "$T/own" "$T/emptyenv"
printf '#!/usr/bin/env bash\necho "own-samtools 9.9"\n' > "$T/own/samtools"; chmod +x "$T/own/samtools"
printf '%s\n' "ENV_BIN=$HERE/mock_bin" "MEGAN_DIR=$T/megan" "BLAST_DB=$T/nt" "THREADS=2" "SAMTOOLS_BIN=$T/own/samtools" > "$T/own.conf"
"$B" check basecalling -c "$T/own.conf" $K >"$T/last.log" 2>&1 || true
grep -q "own-samtools 9.9" "$T/last.log" && grep -q "$T/own/samtools" "$T/last.log" && ok "SAMTOOLS_BIN beats the samtools of ENV_BIN" || { bad "SAMTOOLS_BIN not used"; head -20 "$T/last.log"; }
printf '%s\n' "ENV_BIN=$HERE/mock_bin" "MEGAN_DIR=$T/megan" "BLAST_DB=$T/nt" "BLASTN_BIN=$T/own/does_not_exist" > "$T/own2.conf"
"$B" check meganise -c "$T/own2.conf" >"$T/last.log" 2>&1 || true
grep -q "BLASTN_BIN=.*not an executable file" "$T/last.log" && ok "a BLASTN_BIN that is not executable gives a warning" || bad "no warning for a bad BLASTN_BIN"
grep -q "$HERE/mock_bin/blastn" "$T/last.log" && ok "  and the tool is looked up in PATH instead" || bad "no fallback to PATH"
printf '%s\n' "ENV_BIN=$T/emptyenv" "MEGAN_DIR=$T/megan" "BLAST_DB=$T/nt" > "$T/own3.conf"
if ! PATH="/usr/bin:/bin" command -v NanoFilt >/dev/null 2>&1; then
  if PATH="/usr/bin:/bin" "$B" check cleanreads -c "$T/own3.conf" $K >"$T/last.log" 2>&1; then bad "check should fail without NanoFilt"; else ok "check fails when a tool is missing"; fi
  grep -q "NANOFILT_BIN=/path/to/NanoFilt" "$T/last.log" && grep -q "install.sh" "$T/last.log" && ok "  the message says how to fix it (install.sh or NANOFILT_BIN)" || bad "missing-tool hint: $(grep -i nanofilt "$T/last.log")"
fi

if "$B" cleanreads -o "$T/empty" $K $C >"$T/last.log" 2>&1; then bad "cleanreads with no input should fail"; else grep -q "needs duplex BAM" "$T/last.log" && ok "cleanreads without input -> clear message" || bad "cleanreads message"; fi
if "$B" meganise -o "$T/empty2" $C >"$T/last.log" 2>&1; then bad "meganise with no input should fail"; else grep -q "needs FASTA/FASTQ" "$T/last.log" && ok "meganise without input -> clear message" || bad "meganise message"; fi
if "$B" basecalling -i "$T/nonexistent" -o "$T/e6" $K $C >"$T/last.log" 2>&1; then bad "missing pod5 should fail"; else ok "missing input rejected"; fi
if "$B" nonsense >"$T/last.log" 2>&1; then bad "unknown command should fail"; else ok "unknown command rejected"; fi
for gone in flye blastNxml MEGANise blastNphy; do
  if "$B" "$gone" -i "$T/pod5" -o "$T/gone" $C >"$T/last.log" 2>&1; then bad "'$gone' should not exist here"; fi
done; ok "removed module names are rejected"

echo; [ "$fail" = 0 ] && echo "ALL TESTS PASSED" || { echo "SOME TESTS FAILED"; exit 1; }
