# MEGANiseONT — Manual

**Version 1.0.3** · nanopore **pod5 → duplex reads → clean reads → BLAST + MEGAN (reads per taxon)**

This manual has three parts.

* **Part 1 — Tutorials.** Step-by-step recipes for the analyses you can do with the package. Every command in it is a command that `MEGANiseONT` accepts (they are checked with `--dry-run` for every release).
* **Part 2 — Reference.** Modules and workflows, input and output layout, databases, every setting of the config file.
* **Part 3 — Complete option reference.** The full, detailed text of every help page. The built-in `--help` pages are short; whatever they leave out is here.

In all examples `reads.fasta`, `pod5/`, `/db/nt` … are placeholders for your own files or folders.

MEGANiseONT is one of several stand-alone packages of the same family (all at <https://github.com/ONT-sequence-analyses>); the multi-purpose package ONTanalyzer contains all of them.

---

# Part 1 — Tutorials

## Contents
1. First steps: check the installation
2. The whole pipeline: choose a workflow
3. Several runs or sub-folders in one command
4. Running the modules one after the other
5. Clean reads from duplex BAMs you already have
6. BLAST + MEGAN from reads: `MEGANise`
7. MEGAN from BLAST XML you already have
8. Getting a BLAST database
9. Config file, `--set`, resume, `--force`, `--dry-run`
10. Reading the results and rebuilding the report
11. When something goes wrong
12. Writing the command from a sentence: `MakeSyntax`

---

## 1. First steps: check the installation

```bash
MEGANiseONT --help                # what the program does and which options exist
MEGANiseONT check                 # verify every program and the GPU and the databases
MEGANiseONT check MEGANise --blast-db /db/nt     # what the BLAST + MEGAN module needs, incl. the database
```

`check` lists every program with its path and version and says what is missing. Fix the missing ones with `./install.sh` (see the README), or give a path: `./install.sh --samtools-path /opt/samtools/bin/samtools`.

Every module and every workflow has its own short help page: `MEGANiseONT basecalling --help`, `MEGANiseONT MEGANise --help`, `MEGANiseONT basecalling-cleanreads-MEGANise --help`. `MEGANiseONT --help-all` prints all of them, and Part 3 of this manual has the same pages with every option explained in full.

Nothing is run by `check` except version queries. To see what a real command *would* do without running it, add `--dry-run` to it (tutorial 9).

---

## 2. The whole pipeline: choose a workflow

A workflow chains modules; `-i` is the input of the **first** one. This package has three workflows:

| you want | workflow | result |
|---|---|---|
| reads per taxon in MEGAN | `basecalling-cleanreads-MEGANise` (alias `all`, or just `MEGANiseONT`) | `03_MEGANise/*.rma6` |
| the same, from duplex BAMs | `cleanreads-MEGANise` | `03_MEGANise/*.rma6` |
| only clean reads | `basecalling-cleanreads` (= the stand-alone package ONT2cleanDuplex) | `02_cleanreads/fastq/*.clean.fastq` |

```bash
# multiplexed run (barcoded kit), taxonomic classification:
MEGANiseONT basecalling-cleanreads-MEGANise -i pod5 -o results/run1 --kit SQK-NBD114-24 --blast-db /db/nt

# one sample, no barcodes (ligation kit), more reads blasted than the default 10 %:
MEGANiseONT basecalling-cleanreads-MEGANise -i pod5 -o results/sample1 --kit SQK-LSK114 --blast-db /db/nt --random-percent 30

# only the clean reads:
MEGANiseONT basecalling-cleanreads -i pod5 -o results/run1 --kit SQK-NBD114-24
```

What happens, per barcode:

1. **basecalling** — `dorado basecaller --kit-name`, `dorado demux`, a pod5 subset per barcode, `dorado duplex`. Result: `01_basecalling/duplex/barcode01.duplex.bam`, … and a table of duplex read counts. With a kit without barcodes, `dorado duplex` runs once on the whole run.
2. **cleanreads** — simplex reads that went into a duplex read are removed, adapters and barcodes trimmed (primers never), porechop, then a filter on read quality (`--min-q`, default 20), length (`--min-len`, default 1000) and GC. Result: `02_cleanreads/fastq/*.clean.fastq` and the same reads as FASTA in `02_cleanreads/fasta/`.
3. **MEGANise** — `blastn` against your database, then the MEGAN import; see tutorials 6 and 7.

At the end an HTML report is written: `results/run1/MEGANiseONT_report.html`.

**Notes**

* `--kit` is required for `basecalling` and `cleanreads`; it decides whether the run is barcoded. A kit that is not in the built-in list makes MEGANiseONT ask, or you say it yourself: `--multiplexed yes`.
* A faster, less accurate basecalling model: `--model hac` (default `sup`).
* `MEGANise` blasts **a random 10 %** of the reads by default (tutorial 6).
* The package name works as a workflow name: `MEGANiseONT -i pod5 -o out --kit … --blast-db …`.
* The command can be run again: finished steps are skipped (tutorial 9). Use `--dry-run` first on a new data set.

---

## 3. Several runs or sub-folders in one command

**Situation:** a project folder with several runs, each with its own `pod5` folder somewhere below.

```
project/
  run1/pod5/*.pod5
  run2/sub/pod5/*.pod5
```

```bash
MEGANiseONT basecalling-cleanreads-MEGANise -i project -o results --kit SQK-NBD114-24 --blast-db /db/nt
```

Every folder (at any depth) that directly holds the input files of the first module (`.pod5` here) is analysed **on its own**. Results go to `results/run1/…` and `results/run2/sub/…`. Extra files:

| file | content |
|---|---|
| `results/unit_map.tsv` | result folder, input folder, number of input files, run name, status |
| `results/combined_read_statistics.tsv` | the read statistics of all folders in one table |
| `results/combined_report.html` | links to the report of every folder |
| `results/<unit>/input_path.txt` | where the data of this folder came from |

A failing folder does not stop the others. The exit status is 1 if any folder failed; run the same command again and only the unfinished folders are redone.

Folders called `*_fail`, `*_skip` and hidden folders are skipped. To include them: `--include-fail-skip`.

### `--flat` and `--pool` (from `cleanreads` on)

These do not exist for `basecalling` (every pod5 folder is always its own unit). From `cleanreads` on:

| option | meaning |
|---|---|
| *(none)* | every folder = its own analysis, own result folder |
| `--flat` | ONE run: a folder with sub-folders = one sample per sub-folder, all results together in the output folder |
| `--pool` | merge the reads of the files into ONE sample |
| `--flat --pool` | merge the reads of all folders into ONE sample |

```bash
# five sequencing files of the same sample, in folders lane1/ … lane5/, should give ONE sample:
MEGANiseONT cleanreads -i duplex_bams -o results --kit SQK-NBD114-24 --flat --pool
```


For `MEGANise` as first module the same rules apply to folders of FASTA/FASTQ (or BLAST XML) files; `--pool` exists for `cleanreads` only.

---

## 4. Running the modules one after the other

Every module can be run alone. A module without `-i` reads the output of the previous module in the same `-o`:

```bash
MEGANiseONT basecalling -i pod5 -o results/run1 --kit SQK-NBD114-24
MEGANiseONT cleanreads  -o results/run1 --kit SQK-NBD114-24
MEGANiseONT MEGANise    -o results/run1 --blast-db /db/nt      # BLAST + MEGAN of the clean reads
```

The first two lines are the same thing as `MEGANiseONT basecalling-cleanreads -i pod5 -o results/run1 --kit SQK-NBD114-24`; the result of `basecalling` is `results/run1/01_basecalling/duplex/*.duplex.bam`, that of `cleanreads` is in `results/run1/02_cleanreads/`.

This is useful when you want to look at the duplex counts or the clean reads before you go on, or to change a setting between the steps. It is also how you run the BLAST + MEGAN part again with other settings: `MEGANise` can be repeated with `--force` on the same `-o` without redoing the basecalling.

---

## 5. Clean reads from duplex BAMs you already have

**Situation:** the basecalling was done elsewhere; you have duplex BAM (or FASTQ) files.

```bash
MEGANiseONT cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24
MEGANiseONT cleanreads-MEGANise -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --blast-db /db/nt    # cleaning + BLAST + MEGAN in one command
```

Input shapes: one BAM/FASTQ file = one sample; a folder of files = one sample per file; with `--pool` all files of a folder = one sample.

**Changing the filters**

```bash
MEGANiseONT cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --min-q 18 --min-len 500
MEGANiseONT cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --set USE_PORECHOP=0      # no porechop
MEGANiseONT cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --set MIN_GC=0.2 --set MAX_GC=0.8
```

The read quality is the error-probability based one: `Q = −10·log10(mean(10^(−q/10)))` over the bases of the read. A mean of Phred values is never used (a read with Q10 and Q20 bases is Q 12.6, not 15).

---

## 6. BLAST + MEGAN from reads: `MEGANise`

**Situation:** clean reads (FASTA or FASTQ) and a local BLAST database; you want the number of reads per taxon in MEGAN.

```bash
MEGANiseONT MEGANise -i fasta -o results --blast-db /db/nt --blast-threads 8
```

What happens:

1. FASTQ input is converted to FASTA; the reads to blast are chosen (default: **a random 10 %**, see below).
2. `blastn -outfmt 5` against `--blast-db` → `03_MEGANise/blast_xml/*.xml`.
3. The TaxIDs of the hits are read from the BLAST database and written to `03_MEGANise/acc2taxid.tsv` — **no MEGAN mapping file is needed**.
4. `blast2rma` imports every XML into MEGAN with the **long-read LCA** and counts the **number of reads** per taxon → `03_MEGANise/<sample>.rma6`, plus `<sample>.summary.txt` (taxonomy summary) and a read-count check.

**Choosing the reads to blast** (at most ONE of the three; giving any of them replaces the default):

```bash
MEGANiseONT MEGANise -i fasta -o results --blast-db /db/nt                           # default: a random 10 % of the reads
MEGANiseONT MEGANise -i fasta -o results --blast-db /db/nt --random-percent 100      # all reads
MEGANiseONT MEGANise -i reads.fastq -o results --blast-db /db/nt --bestQ-percent 50  # the best 50 % by read quality (FASTQ only)
MEGANiseONT MEGANise -i fasta -o results --blast-db /db/nt --longest-percent 30      # the longest 30 %
MEGANiseONT MEGANise -i fasta -o results --blast-db /db/nt --random-percent 20 --seed 7
```

**Other options**

| option | meaning |
|---|---|
| `--blast-threads N` | blastn threads (default 4) |
| `--blast-only` | stop after the BLAST XML (no MEGAN import) — useful on a machine without MEGAN |
| `--assign alignedBases` | MEGAN counts nucleotides instead of reads (default `readCount`) |
| `--set MEGAN_READS=short` | short-read naive LCA instead of long-read LCA |
| `--set BLAST_EVALUE=1e-20` | the e-value of the search (default `10e-30`); also `BLAST_MAX_TARGET_SEQS` (10) and `BLAST_EXTRA` |
| `MEGAN_DIR` (config) | the MEGAN folder that holds `tools/blast2rma` |

Open the `.rma6` files in MEGAN. The XML file names carry the settings: `BC01.fasta-10-10e30-nt.xml` = sample, hits kept per read (`BLAST_MAX_TARGET_SEQS`), e-value (`10e-30`), database name.

---

## 7. MEGAN from BLAST XML you already have

**Situation:** the BLAST search was done before (or elsewhere); you only need the MEGAN import.

```bash
MEGANiseONT MEGANise -i xmls -o results --fasta-dir fasta --blast-db /db/nt
```

* `-i` is a BLAST XML file or a folder of them (XML made with `-outfmt 5`); `--fasta-dir` holds the query FASTA files the XML was made from (MEGAN needs the reads).
* `--blast-db` is still needed: the TaxIDs of the hits are looked up in it, so use the database the XML was made with.
* The BLAST search is skipped.

Two steps on two machines:

```bash
MEGANiseONT MEGANise -i fasta -o results --blast-db /db/nt --blast-only       # the machine with the database
MEGANiseONT MEGANise -i results/03_MEGANise/blast_xml -o results2 --fasta-dir fasta --blast-db /db/nt   # the machine with MEGAN
```

---

## 8. Getting a BLAST database

MEGANise needs a local BLAST nucleotide database. NCBI `nt` is the usual choice (> 300 GB).

```bash
mkdir -p /data/blastdb && cd /data/blastdb
update_blastdb.pl --decompress nt          # the full nt (resumable: run the same command again)
update_blastdb.pl --decompress core_nt     # smaller alternative: nt without most eukaryotic chromosomes
```

`update_blastdb.pl` is part of BLAST+, which `install.sh` installs; or let the installer do it: `./install.sh --with-nt /data/blastdb`.

Tell MEGANiseONT where it is with the path **with the database name and without any extension** — `/data/blastdb/nt` (not the folder, not `nt.000.nhr`):

```bash
MEGANiseONT MEGANise -i fasta -o results --blast-db /data/blastdb/nt          # per run
```

or once in the config: `BLAST_DB=/data/blastdb/nt`. `MEGANiseONT check MEGANise` runs `blastdbcmd -info` on it. The same database is used to look up the TaxIDs of the hits, so BLAST XML must have been made with it. Your own database made with `makeblastdb -parse_seqids -taxid_map …` also works if it carries TaxIDs.

---

## 9. Config file, `--set`, resume, `--force`, `--dry-run`

**Precedence:** built-in defaults < config file < command line.

The config file is looked for in this order: `-c FILE`, `./MEGANiseONT.conf`, `~/.config/MEGANiseONT/MEGANiseONT.conf`, `<package>/config/MEGANiseONT.conf` (written by `install.sh`). A commented example with every setting is `config/MEGANiseONT.conf.example`; it is a plain shell file (`KEY=value`, no spaces around `=`).

```bash
MEGANiseONT cleanreads -i duplex_bams -o out --kit SQK-NBD114-24 -c my_settings.conf
MEGANiseONT MEGANise -i fasta -o out --blast-db /db/nt --set MEGAN_READS=short --set BLAST_EVALUE=1e-20
```

`--set KEY=VALUE` overrides any setting for this run only (one `--set` per setting). The list of keys: Part 2, section “Config keys”.

**Resume.** Finished work is skipped when you run the same command again: duplex BAMs, cleaned samples, finished BLAST searches. A workflow skips modules that are complete (`.done_<module>`). With nested folders only the unfinished folders are run.

**`--force`** redoes everything.

**`--dry-run`** prints the plan and every command, and changes nothing:

```bash
MEGANiseONT basecalling-cleanreads-MEGANise -i pod5 -o results/run1 --kit SQK-NBD114-24 --blast-db /db/nt --dry-run
```

Use it to check a new command line, and to see exactly which tool is called with which options.

---

## 10. Reading the results and rebuilding the report

```
results/run1/
  01_basecalling/   duplex/<barcode>.duplex.bam    counts/duplex_counts.tsv
  02_cleanreads/    fastq/*.clean.fastq   fasta/BCnn.fasta   cleanreads_report.tsv/.html   sample_map.tsv   skipped_samples.txt
  03_MEGANise/      blast_xml/*.xml   *.rma6   *.summary.txt   acc2taxid.tsv   megan_batch_summary_*.csv
  logs/             run_info.tsv   software_versions.tsv   <module>.log
  read_statistics.tsv   MEGANiseONT_report.html   report_tables/   report_plots/
```

Only the folders of the modules that ran exist. Where to look first:

| question | file |
|---|---|
| How many duplex reads per barcode? | `01_basecalling/counts/duplex_counts.tsv` |
| How many reads were lost in each cleaning step? | `02_cleanreads/cleanreads_report.tsv`, or `read_statistics.tsv` |
| Which barcode became which sample? | `02_cleanreads/sample_map.tsv` |
| Which taxa, and how many reads each? | the `.rma6` in MEGAN, or `03_MEGANise/<sample>.summary.txt` |
| Did every read get counted? | the read-count check of MEGANise (in the log and the report) |
| Which software and version did what? | `logs/software_versions.tsv` (also in the report) |
| What exactly was the command line? | the report, section “run summary”, and `logs/run_info.tsv` |

The report `MEGANiseONT_report.html` is one self-contained file with the plots embedded. To rebuild it for a finished run (for example after you edited a table):

```bash
MEGANiseONT report -o results/run1
```

`--no-report` on a run switches the automatic report off.

---

## 11. When something goes wrong

| symptom | what to do |
|---|---|
| a tool is not found | `MEGANiseONT check`; then `./install.sh` or `./install.sh --<tool>-path /path/to/tool`; a path in `config/MEGANiseONT.conf` beats the same tool in `PATH` |
| `dorado duplex` crashes (exit 139 = segmentation fault, 137 = killed, often out of memory) | the log is `01_basecalling/logs/dorado_duplex_<barcode>.log`. A crash is retried once with `--batchsize 64`. Set `DORADO_DUPLEX_RETRY_EXTRA` to change that, or `DORADO_DUPLEX_EXTRA="--device cuda:0"` to choose a GPU |
| the run stopped half way | run the same command again; finished work is skipped |
| a folder failed in a nested run | see its status in `unit_map.tsv` and its log; the other folders are complete; fix and rerun |
| MEGANise: counts do not match | the read-count check compares with the FASTA that was really blasted; with the default 10 % that is 10 % of the reads, not all of them |
| MEGANise: no taxa / “taxon unknown” | `--blast-db` must be the database the XML was made with (the TaxIDs are read from it); check `acc2taxid.tsv` is not empty; `--set MEGAN_TAXA_OPTION=-a2t` if your MEGAN version needs the accession option |
| the report is missing | the run was started with `--no-report`, or it failed before the end: `MEGANiseONT report -o OUTDIR` |

## 12. Writing the command from a sentence: `MakeSyntax`

`MEGANiseONT MakeSyntax "…"` turns a sentence into the complete command line (or the few command lines) that do what you describe. It **prints commands only; it
never runs anything**, and it works **offline** — there is no AI service behind it: it looks for the words people use for the options (typos are tolerated,
`organnel` is understood), reads numbers (`2000`, `2 kb`, `q10`, `10q`, `>= 10`, `10 percent`, `32 threads`) and then checks what every command needs.
**What is missing is asked for**, one question at a time, instead of printing an incomplete command. If you run it in a script (or add `--no-ask`), the open
questions are printed together with the `--answer` options that answer them, and the exit status is 2.
MEGANiseONT contains only some of the modules of the family. A sentence that needs a module this package does not have is answered with the question "Continue with the rest? (yes / no)"; with *yes* the commands of the modules it has are printed, with *no* nothing is printed and the message says which package has the module (ONTanalyzer has all of them).


Example — the sentence says nothing about the organism's genus, the kit, the paths or the BLAST database:

```bash
MEGANiseONT MakeSyntax "pod5 folder /data/run7/pod5, kit SQK-NBD114-24, which species are in my sample" --no-ask
```
```text
I understood:
  goal                     taxonomy (BLAST + MEGAN)   ("which species")
  input                    /data/run7/pod5
  input kind               pod5   ("pod5")
  kit                      SQK-NBD114-24   ("kit name")

I need 2 more answer(s) before I can give you a complete command:
 1. Where is the BLAST database (e.g. /db/nt)?  (needed to find the taxa)
 2. Name of the output folder?

Rerun with the answers, e.g.:
  MEGANiseONT MakeSyntax 'pod5 folder /data/run7/pod5, kit SQK-NBD114-24, which species are in my sample' --answer blast_db=<...> --answer outdir=<...>
(or run it in a terminal without --no-ask: it then asks the questions one by one)
```

Give the answers in advance (or answer the questions in the terminal when you do not use `--no-ask`):

```bash
MEGANiseONT MakeSyntax "pod5 folder /data/run7/pod5, kit SQK-NBD114-24, which species are in my sample" \
    --answer blast_db=/db/nt \
    --answer outdir=megan_run7
```
```text
I understood:
  goal                     taxonomy (BLAST + MEGAN)   ("which species")
  input                    /data/run7/pod5
  input kind               pod5   ("pod5")
  kit                      SQK-NBD114-24   ("kit name")

Run this command:

  MEGANiseONT basecalling-cleanreads-MEGANise -i /data/run7/pod5 -o megan_run7 --kit SQK-NBD114-24 \
        --blast-db /db/nt

What the options do:
  --kit SQK-NBD114-24                sequencing kit SQK-NBD114-24
  --blast-db /db/nt                  BLAST database /db/nt

Before running: 'MEGANiseONT check <module>' tests that the needed programs are installed (MEGANiseONT check basecalling-cleanreads-MEGANise); add --dry-run to any command to see the plan first.
```

Things to know

* Every command is built only from the options of **this** package; words it does not use are listed under "Words not used", so nothing is silently ignored.
* When no single workflow of the package covers everything the sentence asks for, the output is **several commands for the same output folder**, run one
  after the other; the later ones have no `-i` and take the result of the earlier one.
* `--verify` runs every printed command with `--dry-run` through the real program (needs the programs of the package, nothing is analysed) and stops with status 4
  if one of them is not accepted. `--save FILE` also writes the commands to a shell script. `--quiet` prints only the commands.
* Taught phrases: when it does not know a word you use, `--teach "PHRASE" --means "WHAT"` remembers it for you (`--means` is a list of options of this package, e.g.
  `"--contam-taxa Bacteria"`, or `concept:NAME`); `--phrasebook` lists the taught phrases and the concepts; `--forget "PHRASE"` removes one. Your phrasebook is
  `~/.config/MEGANiseONT/makesyntax_phrases.tsv`; `config/makesyntax_phrases.tsv` in the package folder (create it, same format) is shared with the whole lab.
* Names that come from the organism (the BUSCO lineage, the taxon for the organelle references) are suggestions: check the BUSCO lineage with
  `busco --list-datasets` for the version you installed, or delete the option to let BUSCO choose.
* The explanation under "What the options do" and the notes are part of the output: read them before you run the commands, and run `MEGANiseONT check` for the modules
  used.

---

# Part 2 — Reference

## Modules and workflows

| module | input → output | what it does |
|---|---|---|
| `basecalling` | pod5 folder → `01_basecalling/duplex/*.duplex.bam`, `counts/duplex_counts.tsv` | multiplexing kit: `dorado basecaller --kit-name` → `dorado demux --no-classify` → per barcode: read IDs → `pod5 subset` → `dorado duplex`. Other kits: `dorado duplex` on the whole run. Simplex calls, demux BAMs and pod5 subsets are deleted afterwards (`--keep-intermediate` keeps them). |
| `cleanreads` | duplex BAM/FASTQ → `02_cleanreads/` | remove simplex reads that contributed to duplex reads (`dx:i:-1`) → trim adapters and barcodes (multiplexed: `dorado demux --kit-name` again per barcode; otherwise `dorado trim --sequencing-kit --no-trim-primers`; primers are never trimmed) → porechop → minimum average Q (`--min-q`, 20) → minimum length (`--min-len`, 1000) → GC (0.01–0.99) → rename reads → FASTQ + FASTA. |
| `MEGANise` | FASTA/FASTQ or BLAST XML → `03_MEGANise/blast_xml/*.xml`, `03_MEGANise/*.rma6` | `blastn -outfmt 5` against the local database, then `blast2rma` with long-read LCA and read counts; TaxIDs from the BLAST database (`acc2taxid.tsv`); taxonomy summary per sample; read-count check. Default: a random 10 % of the reads. |

| workflow | starts from | stand-alone package |
|---|---|---|
| `basecalling-cleanreads-MEGANise` (also `all`, or `MEGANiseONT`) | pod5 folder | MEGANiseONT |
| `cleanreads-MEGANise` | duplex BAM/FASTQ | — |
| `basecalling-cleanreads` | pod5 folder | ONT2cleanDuplex |

`-i` of a workflow is the input of its **first** module. Other chains: run the modules one after the other with the same `-o` (a module without `-i` reads the previous module's output). The other stand-alone packages are at <https://github.com/ONT-sequence-analyses>

## Sequencing kits

`--kit NAME` (or `KIT_NAME` in the config) is required for `basecalling` and `cleanreads`. It decides whether the run is multiplexed.

* Barcoded kits (recognized by `NBD`, `RBK`, `RAB`, `16S`, `PCB`, `MAB`, `PBK`, `PBC`, `LWB`, `RLB`, `RPB`, `BCS` in the name) → basecall, demux, duplex per barcode.
* Non-barcoded kits (`LSK`, `RAD`, `ULK`, `DCS`, `PCS`, `RNA`, `APK`, `LRK`, `CS9`) → duplex on the whole run.
* Any other kit: MEGANiseONT asks, or you give `--multiplexed yes|no`.

## Input shapes for `cleanreads`

| input | what is cleaned |
|---|---|
| one `.bam` / `.fastq` / `.fq` (`.gz` ok) | that file, one sample |
| folder with read files | all files of the folder = one sample (e.g. `barcode01/`); loose files in `-i` itself: one sample per file (`--pool`: one sample) |
| folder with sub-folders (any depth) | one analysis per folder (`--flat`: one sample per folder in one run) |

`unclassified*`, `*_fail`, `*_skip` and hidden names are skipped. Directly after `basecalling`, each barcode is cleaned on its own (unclassified is never part of it). A label containing `barcodeNN` gives the FASTA name `BCNN`.

## Nested input folders

A **unit** is any folder, at any depth, that directly holds the input files of the first module (`.pod5`; BAM/FASTQ; FASTA/FASTQ; BLAST `*.xml`). Every unit is analysed on its own and its results go to `OUTDIR/<path below -i>/`. `-n NAME` is the run name; with nested folders each unit is called `NAME_<path with _>`. A single folder (even deep below `-i`) gives flat output in `OUTDIR`. The folders MEGANiseONT itself made in an earlier run (`01_basecalling/duplex`, `02_cleanreads/fastq` …) are not repeated in the new paths, so the output of an earlier run can be used as `-i`.

## Read statistics

The quality of a read is the **error-probability based** one: `Q = −10·log10( mean( 10^(−q/10) ) )` over the bases of the read; the mean Q of a set of reads is calculated the same way over the reads. For every unit a read-statistics funnel is written (`read_statistics.tsv`): reads, bases, mean read length, N50, mean and median read Q after every step of every module that ran (all reads of the barcode → duplex reads → cleanreads steps → reads sent to BLAST → reads with a BLAST hit → reads assigned to a taxon). `MEGANiseONT check cleanreads` verifies with a two-read test that your NanoFilt filters by error probability, too.

## Report

At the end of every run (and with `MEGANiseONT report -o OUTDIR`) `MEGANiseONT_report.html` is written, plus `report_tables/*.tsv` and `report_plots/*.png`. Sections depend on the modules that ran: run summary (command line, version, paths, settings that differ from the defaults), read statistics, basecalling counts, cleanreads steps and histograms, BLAST / MEGAN (reads blasted and hit, reads per taxon, top taxa), the software used for which part of the analysis with versions, and the paths of all result files. Nested runs get one report per unit plus `combined_report.html`.

## Output of each analysis module

**MEGANise** (`03_MEGANise/`): `blast_xml/*.xml` (and `fasta/` when FASTQ was converted), `<sample>.rma6`, `<sample>.summary.txt`, `acc2taxid.tsv`, `megan_batch_summary_*.csv`, `megan_logs/`.

## Databases

MEGANiseONT installs programs, not databases. `MEGANiseONT check` tells you whether the databases are found.

| database | needed for | how to get it |
|---|---|---|
| Dorado models | basecalling | downloaded by dorado at first use (internet) |
| BLAST database (`nt`, `core_nt` or your own) | MEGANise | tutorial 8 |

## Software

The table of programs, what uses them, where `install.sh` gets them and how to point to your own copy is in the README (“Software needed”). Rule for every program: a path you give (`--<tool>-path`, or `<TOOL>_BIN=` in the config) is used and nothing is installed for it; otherwise `install.sh` installs it and writes its path into `config/MEGANiseONT.conf`. A path in the config always beats the same program found in `PATH`.

## Resume, `--force`, `--dry-run`

Finished work is skipped on rerun (duplex BAMs, cleaned samples, complete BLAST XML, existing `.rma6`); a workflow skips completed modules (`.done_<module>`); with nested folders only the unfinished units are run. `--force` redoes everything; `--dry-run` shows the plan.

## Config keys

Every setting of `config/MEGANiseONT.conf` can also be given for one run with `--set KEY=VALUE`. A key that is commented out (`#`) in the example has no default value of its own (the built-in default applies; see the comment). Precedence: built-in defaults < config file < command line. The config file is looked for in this order: `-c FILE`, `$ONTANALYZER_CONFIG`, `./MEGANiseONT.conf`, `~/.config/MEGANiseONT/MEGANiseONT.conf`, `<package>/config/MEGANiseONT.conf` (written by `install.sh`).

| key | example / default | meaning |
|---|---|---|
| `THREADS` | `32` | default: all available cores |
| `INCLUDE_FAIL_SKIP` | `1` | also analyse *_fail / *_skip folders (or --include-fail-skip) |
| `FLAT` | `1` | cleanreads onwards: ONE run, one sample per sub-folder, as before (or --flat); not for basecalling |
| `POOL` | `1` | merge the reads into ONE sample (with --flat: of all folders) (or --pool) |
| `KIT_NAME` | `SQK-NBD114-24` | sequencing / barcoding kit of the run (or --kit on the command line) |
| `MULTIPLEXED` | `auto` | auto = look the kit up (unknown kit -&gt; MEGANiseONT asks); yes / no to force |
| `DORADO_MODEL` | `sup` | 'sup' = automatically chosen super-accuracy model (needs internet the first time, or: `dorado download --model sup`) |
| `DORADO_EXTRA` | `""` | extra options for dorado basecaller / duplex |
| `DORADO_DUPLEX_EXTRA` | `""` | extra options for dorado duplex only, e.g. "--device cuda:0" |
| `DORADO_DUPLEX_RETRY_EXTRA` | `"--batchsize 64"` | after a crash (segmentation fault ...) dorado duplex is run once more with these added; "" = no retry |
| `DORADO_DEMUX_EXTRA` | `""` | extra options for dorado demux |
| `INCLUDE_UNCLASSIFIED` | `0` | 1 = also run duplex on the reads dorado could not assign to a barcode |
| `KEEP_INTERMEDIATE` | `0` | 1 = keep simplex calls, demux BAMs and pod5 subsets (large) |
| `USE_PORECHOP` | `1` | 0 = skip the porechop adapter-cleanup step |
| `MIN_Q` | `20` | minimum mean read quality |
| `MIN_LEN` | `1000` | minimum read length |
| `MIN_GC` | `0.01` | minimum GC fraction |
| `MAX_GC` | `0.99` | maximum GC fraction |
| `CLEAN_POOL` | `1` | loose files of the input folder are ONE sample instead of one sample per file |
| `BEST_Q_PERCENT` | `50` | best X % by mean read quality (FASTQ input only; after cleanreads the FASTQ is used automatically) |
| `LONGEST_PERCENT` | `50` | longest X % of the reads (FASTA or FASTQ) |
| `RANDOM_PERCENT` | `100` | random X % of the reads (FASTA or FASTQ); 100 = all reads, also for MEGANise |
| `SUBSET_SEED` | `1` | seed of the random subset |
| `BLAST_DB` | `/path/to/blastdb/nt` | local database prefix (e.g. .../nt  -&gt; nt.00.nin ...); or --blast-db |
| `BLAST_THREADS` | `4` | blastn threads; or --blast-threads |
| `BLAST_MAX_TARGET_SEQS` | `10` |  |
| `BLAST_EVALUE` | `10e-30` |  |
| `BLAST_EXTRA` | `""` |  |
| `MEGAN_TAXA_OPTION` | `-s2t` | blast2rma option that receives acc2taxid.tsv (-a2t = accession-to-taxonomy file) |
| `MEGAN_BLAST_MODE` | `BlastN` | BlastN for NT searches |
| `MEGAN_READS` | `long` | long / short   (long: long-read LCA) |
| `MEGAN_ASSIGN` | `readCount` | readCount = the NUMBER OF READS per taxon (default) / alignedBases = nucleotides   (or --assign) |
| `MEGAN_SUMMARY` | `1` | 1 = write &lt;sample&gt;.summary.txt next to each .rma6:  rma2info -i &lt;sample&gt;.rma6 $MEGAN_SUMMARY_ARGS &gt; &lt;sample&gt;.summary.txt |
| `MEGAN_SUMMARY_ARGS` | `"-m -c2c Taxonomy -n true -s"` |  |
| `MEGAN_READ_LEVEL` | `0` | 1 = also verify every single read name inside the .rma6 (slower) |
| `MEGAN_IMPORT_ARGS` | `"-ms 50 -me 0.01 -top 10"` | extra blast2rma options |

Program locations (`DORADO_BIN`, `POD5_BIN`, `SAMTOOLS_BIN`, `NANOFILT_BIN`, `PORECHOP_BIN`, `BLASTN_BIN`, `BLASTDBCMD_BIN`, `UPDATE_BLASTDB_BIN`, `MEGAN_DIR`, `ENV_BIN`) are written into the config by `install.sh`; set them by hand to use your own copy.


# Part 3 — Complete option reference (the full text of every help page)

This is the complete, detailed text of every help page of MEGANiseONT, page by page. It names the aliases the short pages leave out (`--pod5`, `--bam`, `--fastq`, `--fasta`, `--xml`, `--xml-dir`) and explains every option in full. The main page is the output of `MEGANiseONT --help`; the other pages are the long form of the built-in short pages (`MEGANiseONT <part> --help`).

## Main page — `MEGANiseONT --help`

```text
MEGANiseONT 1.0.3 - nanopore pod5 -> duplex reads -> clean reads -> BLAST + MEGAN

USAGE
  MEGANiseONT <module|workflow> -i INPUT -o OUTDIR [options]
  MEGANiseONT <module|workflow> --help        options of that part only

MODULES (each can be run alone)
  basecalling   pod5 folder -> duplex BAM per barcode
  cleanreads    duplex BAM/FASTQ -> clean FASTQ + FASTA
  MEGANise      reads -> blastn -> BLAST XML -> .rma6 files for MEGAN

WORKFLOWS (modules chained; -i = input of the first module)
  basecalling-cleanreads-MEGANise   pod5 -> .rma6              (alias: all)
  cleanreads-MEGANise               duplex BAM/FASTQ -> .rma6  
  basecalling-cleanreads            pod5 -> clean reads        
  Other chains: run the modules one after the other with the same -o.

OTHER COMMANDS
  check [module|workflow]   verify tools, GPU, databases
  report -o OUTDIR          rebuild the HTML report of a finished run
  workflows | version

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
  MEGANiseONT basecalling-cleanreads-MEGANise -i pod5 -o results --kit SQK-NBD114-24 --blast-db /db/nt

More: MEGANiseONT <part> --help | --help-all | docs/MEGANiseONT_Manual.md
Other analyses (assembly, BLAST + MEGAN, trees): ONTanalyzer, https://github.com/ONT-sequence-analyses
```

## `MEGANiseONT basecalling --help`

```text
MEGANiseONT 1.0.3 - basecalling

USAGE
  MEGANiseONT basecalling -i INPUT -o OUTDIR [options]
  MEGANiseONT basecalling --help

WHAT IT DOES
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./MEGANiseONT.conf, ~/.config/MEGANiseONT/MEGANiseONT.conf, <bundle>/config/MEGANiseONT.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. MEGANiseONT cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes MEGANiseONT ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

EXAMPLES
  MEGANiseONT basecalling -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24
  MEGANiseONT basecalling -i /data/run1/pod5 -o /data/results/run1 --kit SQK-LSK114 --model hac
```

## `MEGANiseONT cleanreads --help`

```text
MEGANiseONT 1.0.3 - cleanreads

USAGE
  MEGANiseONT cleanreads -i INPUT -o OUTDIR [options]
  MEGANiseONT cleanreads --help

WHAT IT DOES
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (cleanreads)   (also: --bam --fastq)
                          one BAM/FASTQ file (= 1 sample); or a folder with BAM/FASTQ files (1 sample per file; a nested folder
                          with files = 1 sample). unclassified*, *_fail and *_skip are left out
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: MEGANiseONT --help).
  -o, --outdir DIR      output folder; creates in it: 02_cleanreads logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./MEGANiseONT.conf, ~/.config/MEGANiseONT/MEGANiseONT.conf, <bundle>/config/MEGANiseONT.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder)
  --pool                merge the reads of the files into ONE sample (with --flat: the reads of all folders)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

CLEANREADS OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes MEGANiseONT ask.
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

EXAMPLES
  MEGANiseONT cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24
  MEGANiseONT cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24 --min-q 18 --min-len 500
```

## `MEGANiseONT MEGANise --help`

```text
MEGANiseONT 1.0.3 - MEGANise

USAGE
  MEGANiseONT MEGANise -i INPUT -o OUTDIR [options]
  MEGANiseONT MEGANise --help

WHAT IT DOES
  FASTA/FASTQ -> blastn against a local database (e.g. NT) -> BLAST XML -> .rma6 files for MEGAN (number of reads per taxon,
  long-read LCA) with a read-count check. BLAST XML files you already have as input: the BLAST search is skipped and only the
  MEGAN import runs. --blast-only stops after the BLAST XML.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (MEGANise)   (also: --fasta --fastq --xml --xml-dir)
                          one FASTA/FASTQ file, or a folder of them (FASTQ is converted to FASTA);
                          or BLAST XML file(s) = import only (then --fasta-dir: the FASTA the XML was made from)
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: MEGANiseONT --help).
  -o, --outdir DIR      output folder; creates in it: 03_MEGANise/blast_xml 03_MEGANise logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./MEGANiseONT.conf, ~/.config/MEGANiseONT/MEGANiseONT.conf, <bundle>/config/MEGANiseONT.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

MEGANISE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: a random 10 % of the reads.
  --blast-only          stop after the BLAST XML files (no MEGAN import)
  --assign readCount|alignedBases   what MEGAN counts per taxon (default readCount = number of reads)
  --fasta-dir DIR       folder with the query FASTA files (default: the FASTA made by cleanreads / the BLAST step);
                        needed when the input is BLAST XML
  MEGAN itself: MEGAN_DIR in the config file (the folder with tools/blast2rma); more via --set, e.g. MEGAN_READS=short

EXAMPLES
  MEGANiseONT MEGANise -i /data/fasta -o /data/results/run1 --blast-db /db/nt --blast-threads 8
  MEGANiseONT MEGANise -i /data/xmls --fasta-dir /data/fasta -o /data/results/run1      (BLAST XML already there: import only)
```

## `MEGANiseONT basecalling-cleanreads-MEGANise --help`

```text
MEGANiseONT 1.0.3 - workflow basecalling-cleanreads-MEGANise
(= the stand-alone package MEGANiseONT; alias: all)

USAGE
  MEGANiseONT basecalling-cleanreads-MEGANise -i INPUT -o OUTDIR [options]
  MEGANiseONT basecalling-cleanreads-MEGANise --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  basecalling -> cleanreads -> MEGANise
  [basecalling]
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads
  [MEGANise]
  FASTA/FASTQ -> blastn against a local database (e.g. NT) -> BLAST XML -> .rma6 files for MEGAN (number of reads per taxon,
  long-read LCA) with a read-count check. BLAST XML files you already have as input: the BLAST search is skipped and only the
  MEGAN import runs. --blast-only stops after the BLAST XML.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling 02_cleanreads 03_MEGANise/blast_xml 03_MEGANise logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./MEGANiseONT.conf, ~/.config/MEGANiseONT/MEGANiseONT.conf, <bundle>/config/MEGANiseONT.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. MEGANiseONT cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes MEGANiseONT ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

CLEANREADS OPTIONS (the kit options above apply here as well)
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

MEGANISE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: a random 10 % of the reads.
  --blast-only          stop after the BLAST XML files (no MEGAN import)
  --assign readCount|alignedBases   what MEGAN counts per taxon (default readCount = number of reads)
  --fasta-dir DIR       folder with the query FASTA files (default: the FASTA made by cleanreads / the BLAST step);
                        needed when the input is BLAST XML
  MEGAN itself: MEGAN_DIR in the config file (the folder with tools/blast2rma); more via --set, e.g. MEGAN_READS=short

EXAMPLES
  MEGANiseONT basecalling-cleanreads-MEGANise -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt
  MEGANiseONT basecalling-cleanreads-MEGANise -i /data/project -o /data/results --kit SQK-NBD114-24 --blast-db /db/nt   (many pod5 folders)
```

## `MEGANiseONT cleanreads-MEGANise --help`

```text
MEGANiseONT 1.0.3 - workflow cleanreads-MEGANise

USAGE
  MEGANiseONT cleanreads-MEGANise -i INPUT -o OUTDIR [options]
  MEGANiseONT cleanreads-MEGANise --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  cleanreads -> MEGANise
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads
  [MEGANise]
  FASTA/FASTQ -> blastn against a local database (e.g. NT) -> BLAST XML -> .rma6 files for MEGAN (number of reads per taxon,
  long-read LCA) with a read-count check. BLAST XML files you already have as input: the BLAST search is skipped and only the
  MEGAN import runs. --blast-only stops after the BLAST XML.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (cleanreads)   (also: --bam --fastq)
                          one BAM/FASTQ file (= 1 sample); or a folder with BAM/FASTQ files (1 sample per file; a nested folder
                          with files = 1 sample). unclassified*, *_fail and *_skip are left out
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: MEGANiseONT --help).
  -o, --outdir DIR      output folder; creates in it: 02_cleanreads 03_MEGANise/blast_xml 03_MEGANise logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./MEGANiseONT.conf, ~/.config/MEGANiseONT/MEGANiseONT.conf, <bundle>/config/MEGANiseONT.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder)
  --pool                merge the reads of the files into ONE sample (with --flat: the reads of all folders)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

CLEANREADS OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes MEGANiseONT ask.
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

MEGANISE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: a random 10 % of the reads.
  --blast-only          stop after the BLAST XML files (no MEGAN import)
  --assign readCount|alignedBases   what MEGAN counts per taxon (default readCount = number of reads)
  --fasta-dir DIR       folder with the query FASTA files (default: the FASTA made by cleanreads / the BLAST step);
                        needed when the input is BLAST XML
  MEGAN itself: MEGAN_DIR in the config file (the folder with tools/blast2rma); more via --set, e.g. MEGAN_READS=short

EXAMPLES
  MEGANiseONT cleanreads-MEGANise -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt
```

## `MEGANiseONT basecalling-cleanreads --help`

```text
MEGANiseONT 1.0.3 - workflow basecalling-cleanreads

USAGE
  MEGANiseONT basecalling-cleanreads -i INPUT -o OUTDIR [options]
  MEGANiseONT basecalling-cleanreads --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  basecalling -> cleanreads
  [basecalling]
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling 02_cleanreads logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./MEGANiseONT.conf, ~/.config/MEGANiseONT/MEGANiseONT.conf, <bundle>/config/MEGANiseONT.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. MEGANiseONT cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes MEGANiseONT ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

CLEANREADS OPTIONS (the kit options above apply here as well)
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

EXAMPLES
  MEGANiseONT basecalling-cleanreads -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24
```

## `MEGANiseONT MakeSyntax --help`

```text
MEGANiseONT MakeSyntax - write the complete command line(s) from a sentence

USAGE
  MEGANiseONT MakeSyntax "what you want to do" [options]

EXAMPLES
  MEGANiseONT MakeSyntax "pod5 folder /data/run7/pod5, kit SQK-NBD114-24, which species are in my sample"

What is missing is ASKED (one question at a time in a terminal); in a script the open questions are printed instead.
Only commands are printed - nothing is run.

OPTIONS
  --answer KEY=VALUE   answer a question in advance (the key is printed with every question); repeatable
  --ask                always ask on standard input (for pipes and tests)
  --no-ask             never ask: print the open questions and exit with status 2
  --quiet              print only the command(s)
  --save FILE          also write the command(s) to a shell script
  --verify             test every command with --dry-run (needs the tools of the package; nothing is run)
  --teach "PHRASE" --means "WHAT"   teach a phrase: WHAT = options of this package (e.g. "--contam-taxa Bacteria")
                                     or concept:NAME (a synonym of a built-in concept, e.g. concept:contam_cue)
  --forget "PHRASE"    remove a taught phrase
  --phrasebook         list the taught phrases and the concepts that can be taught
  -h, --help           this page

Exit status: 0 = commands printed | 2 = questions are open | 3 = not possible / nothing understood

Phrasebook: /tmp/msdoc8bhmp77w/.config/MEGANiseONT/makesyntax_phrases.tsv  (yours)   and  config/makesyntax_phrases.tsv in the package (shared with the lab).
Words it did not use are listed, and written to makesyntax_unrecognised.log next to your phrasebook - teach them with --teach.
```
