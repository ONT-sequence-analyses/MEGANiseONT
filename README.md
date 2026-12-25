# MEGANiseONT

**MEGANiseONT** turns nanopore **pod5 → duplex reads → clean reads → BLAST → MEGAN `.rma6`** in three modules. Each module runs on its own; two ready-made pipelines chain them. A pod5 folder with **nested folders** is fine: every folder that holds `.pod5` files is analysed separately, and the output keeps the folder paths for traceability.

Repository: <https://github.com/ONT-sequence-analyses/MEGANiseONT> · Version 1.0.0

```bash
git clone https://github.com/ONT-sequence-analyses/MEGANiseONT.git && cd MEGANiseONT
./install.sh --install-miniforge --link-bin ~/.local/bin          # installs every program listed below
MEGANiseONT all -i /path/to/pod5 -o /path/to/results --kit SQK-NBD114-24 --blast-db /path/to/nt
./uninstall.sh                                                    # removes it all again
```

## Software needed (all of it is installed by `./install.sh`, or you point to your own copy)
| program | needed by | `install.sh` installs it from | use your own copy |
|---|---|---|---|
| **Dorado** (2.1.1) — `dorado` | basecalling, cleanreads | ONT download site → `tools/dorado-…/` | `--dorado-path FILE` · `DORADO_BIN` |
| **pod5** — `pod5` | basecalling (barcoded kits) | pip → conda env | `--pod5-path FILE` · `POD5_BIN` |
| **samtools** ≥ 1.17 | basecalling, cleanreads | conda; else built from source (`tools/samtools-…/`) | `--samtools-path FILE` · `SAMTOOLS_BIN` |
| **Porechop** 0.2.4 — `porechop` | cleanreads | GitHub source, built → `tools/Porechop-…/` | `--porechop-path FILE` · `PORECHOP_BIN` |
| **NanoFilt** | cleanreads | conda; else pip | `--nanofilt-path FILE` · `NANOFILT_BIN` |
| **BLAST+** ≥ 2.14 — `blastn`, `blastdbcmd`, `update_blastdb.pl` | meganise | conda; else NCBI binaries (`tools/ncbi-blast-…/`) | `--blast-path FILE-or-DIR` · `BLASTN_BIN`, `BLASTDBCMD_BIN`, `UPDATE_BLASTDB_BIN` |
| **MEGAN Community Edition** (6.25.10) — `blast2rma`, `rma2info` | meganise | MEGAN download site → `tools/megan/` | `--megan-dir DIR` · `MEGAN_DIR` |
| **Python** ≥ 3.8 | helper scripts | conda env (`tools/env`) | any `python3` in PATH |
| **perl** with threads | cleanreads read selection (`--best-q-percent` only) | not installed — comes with Linux | — |
| **BLAST database** (e.g. NCBI NT) | meganise (BLAST and the TaxIDs for MEGAN) | only with `--with-nt DIR` (> 300 GB) | `--blast-db` · `BLAST_DB` |
| **NVIDIA GPU + driver** | basecalling | not installable by a user | — |

A path you give (`--<tool>-path`, or `<TOOL>_BIN=` in the config) is used and nothing is installed for it; otherwise `install.sh` installs it and writes the path it used into `config/MEGANiseONT.conf`. A path in the config always beats the same program found in `PATH`. `MEGANiseONT check` lists what is found and where.

## Modules

| module | input → output | what it does |
|---|---|---|
| `basecalling` | pod5 folder → `01_basecalling/duplex/*.duplex.bam`, `counts/duplex_counts.tsv` | **Multiplexing kit:** `dorado basecaller --kit-name` → `dorado demux --no-classify` → per barcode: read IDs → `pod5 subset` → `dorado duplex`. **Other kits:** `dorado duplex` on the whole run. Then a table of how many duplex reads were made. Simplex calls, demux BAMs and pod5 subsets are deleted at the end (`--keep-intermediate` keeps them). |
| `cleanreads` | duplex BAM/FASTQ (file, folder or nested folders) → `02_cleanreads/` | remove simplex reads that contributed to duplex reads (`dx:i:-1`) → trim adapters/barcodes (multiplexed: `dorado demux --kit-name` again per barcode; otherwise `dorado trim --sequencing-kit --no-trim-primers`; primers are never trimmed) → porechop → min. average Q → min. length → GC → rename reads → FASTQ + FASTA (all clean reads) + a report of reads/bases left after each step |
| `meganise` | FASTA/FASTQ (file or folder) → `03_meganise/*.rma6` | **a random 10 % of the reads by default** → `blastn -outfmt 5` against your local database (`--blast-db`, `--blast-threads`, default 4) → `acc2taxid.tsv` built from that database → `blast2rma … -s2t acc2taxid.tsv` → `rma2info -i <sample>.rma6 -m -c2c Taxonomy -n true -s > <sample>.summary.txt` → read-count cross-check of every file |

## Pipelines

| pipeline | starts from |
|---|---|
| `basecalling-cleanreads-meganise` (alias `all`) | pod5 folder |
| `cleanreads-meganise` | duplex BAM/FASTQ |

`MEGANiseONT <pipeline> -i INPUT -o OUTDIR ...` — `-i` is the input of the **first** module, later modules read the previous module's output automatically. `MEGANiseONT workflows` lists them; `MEGANiseONT check [module|pipeline]` verifies tools, GPU and databases.

## Which reads `meganise` uses
**Default: a random 10 %** of the reads of every sample (seed 1, reproducible; at least one read). Change it with ONE of:

| option | reads used |
|---|---|
| `--random-percent N` (`--seed S`) | a random N % (FASTA or FASTQ) |
| `--longest-percent N` | the longest N % (FASTA or FASTQ) |
| `--best-q-percent N` | the best N % by mean read quality (FASTQ only; in a pipeline MEGANiseONT then reads the clean FASTQ) |
| `--all-reads` | every read |

Choosing `--longest-percent` or `--best-q-percent` switches the random default off by itself; two subsets at once are refused. The subset is logged (`reads used : random 10 % (seed 1)`), and the MEGAN count check compares against the FASTA that was really blasted (`03_meganise/blast_xml/fasta/`). `cleanreads` always keeps all clean reads. Changing the subset on an existing output folder redoes BLAST and the `.rma6` of that sample.

## Taxonomy for MEGAN: no mapping db needed
`meganise` reads the accessions of all `<Hit>` entries of the BLAST XML, asks the BLAST database for their TaxIDs (`blastdbcmd -entry_batch -outfmt "%a %T"`), and writes `03_meganise/acc2taxid.tsv` (`Accession<TAB>TaxID`, no header; every accession with and without version). The table is extended, never rebuilt; accessions missing from the database are reported in the log and left out. `--blast-db` (or `BLAST_DB`) is therefore required. MEGAN's help describes `-s2t` as the *synonyms*-to-taxonomy file and `-a2t` as the *accession*-to-taxonomy file: `-s2t` is the default here; if reads stay unassigned, run with `--set MEGAN_TAXA_OPTION=-a2t`. `MEGAN_READS=long|short` selects long-read LCA (`-lg -alg longReads`, the **default**) or short-read naive LCA. MEGAN counts the **number of reads** per taxon (`-ram readCount`, default); `--set MEGAN_ASSIGN=alignedBases` counts aligned nucleotides instead. Note that blast2rma may also parse taxon names from the hit descriptions by itself (`-tn`, default true).

The taxonomy summary per sample is written next to each `.rma6` (also for already-imported files when missing). Switch off with `--set MEGAN_SUMMARY=0`; change the arguments with `--set MEGAN_SUMMARY_ARGS="..."`. A failing summary is reported in the notes column but does not fail the import.

## Requirements
* Linux x86_64, no root. **NVIDIA GPU + driver** for `basecalling`; other modules need none.
* perl with threads (only for `--best-q-percent`); conda/mamba is used when present (`--install-miniforge` sets it up), without conda the tools are built directly and `make` + `g++` are needed
* Internet during install and for Dorado's first model download
* A local BLAST database (e.g. NCBI NT)

## Install
```bash
git clone https://github.com/ONT-sequence-analyses/MEGANiseONT.git && cd MEGANiseONT     # or: tar xzf MEGANiseONT-2.0.1.tar.gz && cd MEGANiseONT
./install.sh --install-miniforge --link-bin ~/.local/bin
```
For **every** program in the table at the top, `install.sh` first uses the executable you name (`--samtools-path`, `--blast-path`, `--nanofilt-path`, `--pod5-path`, `--dorado-path`, `--porechop-path`, `--megan-dir` — nothing is downloaded for it); everything else is installed: one conda environment in `tools/env` (python and every conda tool you did not name — a single solve), **pod5** with pip, **Dorado** and **MEGAN CE** from their official sites, **Porechop 0.2.4** from GitHub (built from source, not from conda; needs `g++`). If conda is missing, fails, or does not provide a tool, that tool is downloaded and built/unpacked into `tools/<name>/` (samtools from source — needs `make` and `g++` —, BLAST+ as NCBI's precompiled binaries, NanoFilt and pod5 with pip). The path of **every** tool that ends up being used is written into `config/MEGANiseONT.conf` (`SAMTOOLS_BIN=…`, `NANOFILT_BIN=…`, `BLASTN_BIN=…`, `BLASTDBCMD_BIN=…`, `POD5_BIN=…`, `DORADO_BIN=…`, `PORECHOP_BIN=…`, `MEGAN_DIR=…`), then `MEGANiseONT check` runs. Nothing has to be exported by hand: MEGANiseONT puts the configured executables on `PATH` itself. Download failures do not stop the installer; it lists them at the end, and the config is written even if the installer is interrupted. Examples:
```bash
./install.sh --install-miniforge                                   # install everything
./install.sh --blast-path /opt/ncbi-blast/bin --skip-tool porechop # use this BLAST+, no Porechop
./install.sh --skip-env --dorado-path /opt/dorado/bin/dorado       # no conda: PATH tools are used, the rest is built into tools/
```
The conda step uses the fast libmamba solver (mamba/micromamba, conda >= 23.10, or conda-libmamba-solver); with an older conda that only has the classic solver, `--install-miniforge` makes the installer use a private Miniforge in `tools/` instead, because the classic solver can sit on "Solving environment" for hours (Ctrl-C and rerun if you see that). Options: `--prefix`, `--env-name NAME` (use a named conda env instead of `tools/env`), `--skip-env`, `--skip-tool NAME` (samtools nanofilt blast pod5 dorado porechop megan), `--<tool>-path`, `--blast-version`, `--samtools-version`, `--dorado-version`, `--megan-version`, `--porechop-version`, `--porechop-tarball FILE` (offline), `--megan-dir DIR`, `--with-nt DIR`, `--link-bin DIR`, `--dry-run`.

## Nested pod5 folders (several runs / samples in one parent folder)
Give the parent folder as `-i`. MEGANiseONT looks at every folder below it, at any depth, and runs the **whole pipeline separately for each folder that directly contains `.pod5` files**. Folders named `*_fail` / `*_skip` (MinKNOW) and hidden folders are left out (`--set POD5_INCLUDE_FAIL_SKIP=1` includes them).
```
MEGANiseONT all -i /data/project -o /results --kit SQK-NBD114-24 --blast-db /db/nt
/data/project/runA/sample1/*.pod5   ->  /results/runA/sample1/01_basecalling … 03_meganise
/data/project/runC/x/y/z/*.pod5     ->  /results/runC/x/y/z/…
/results/unit_map.tsv               output_folder · input_folder · pod5_files · name · status
/results/runA/sample1/input_path.txt   the pod5 folder this result came from
```
* **Traceability:** the output folder path equals the path below `-i`; every result folder holds `input_path.txt`, and `unit_map.tsv` in the top output folder lists all of them with their status (`ok` / `FAILED`). A `.pod5` file directly in `-i` is analysed as its own run in `OUTDIR/<name of -i>`.
* Run names (sample names for non-barcoded kits) are the path with `/` → `_`, prefixed with `-n NAME_` when `-n` is given.
* A failing folder does not stop the others; the exit code is non-zero if any failed. Rerun the same command to resume: finished modules and files are skipped.
* Only **one** pod5 folder found (even deep inside)? Then the output goes straight into `-o`, as for a plain folder.
* Applies to pipelines and modules that start with `basecalling`. `cleanreads` / `meganise` inputs keep their own rules (see *Input shapes*).

## Dorado duplex crashes
`dorado duplex` output is written to `01_basecalling/logs/dorado_duplex_<sample>.log`. If it crashes (e.g. `free(): corrupted unsorted chunks`, segmentation fault) it is run once more with `--batchsize 64` (`DORADO_DUPLEX_RETRY_EXTRA`, empty = no retry). A sample that still fails is named at the end, the other samples finish, and a rerun redoes only the failed one. Extra duplex-only options: `DORADO_DUPLEX_EXTRA`.

## Kits: multiplexed or not
`--kit NAME` (or `KIT_NAME` in the config) is required for `basecalling` and `cleanreads`. MEGANiseONT knows the common kits: barcoded (`NBD`, `RBK`, `RAB`, `16S`, `PCB`, `MAB`, `PBK`, `PBC`, `LWB`, `RLB`, `RPB`, `BCS` in the name) and non-barcoded (`LSK`, `RAD`, `ULK`, `DCS`, `PCS`, `RNA`, `APK`, `LRK`, `CS9`). For any other kit it **asks whether it is barcoded**; in a non-interactive run pass `--multiplexed yes|no`.

## Input shapes
| module | input | what is processed |
|---|---|---|
| `cleanreads` | one `.bam` / `.fastq` / `.fq` (`.gz` ok) | that file, one sample |
| | folder with read files | one sample per file (`--set CLEAN_POOL=1`: all files = one sample) |
| | folder with sub-folders (any depth) | one sample per sub-folder; `unclassified*`, `*_fail`, `*_skip` are skipped |
| `meganise` | one FASTA/FASTQ file, or a folder of them | one sample per file (FASTQ is converted to FASTA) |

## Output layout
```
OUTDIR/
  01_basecalling/  duplex/<barcodeNN|NAME>.duplex.bam   counts/duplex_counts.tsv
  02_cleanreads/   fastq/*.clean.fastq   fasta/BCnn.fasta (all clean reads)   cleanreads_report.tsv/.html   sample_map.tsv   skipped_samples.txt
  03_meganise/     <sample>.fasta-10-10e30-nt.rma6   <sample>.…summary.txt   acc2taxid.tsv   megan_batch_summary_*.csv   megan_logs/
                   blast_xml/  <sample>.fasta-10-10e30-nt.xml   fasta/ (the reads that were blasted)
  logs/
```

## Resume
Finished work is skipped on rerun (duplex BAMs, cleaned samples, complete BLAST XML, existing `.rma6`); a pipeline skips completed modules (`.done_<module>`). `--force` redoes everything; `--dry-run` shows the plan.

## Notes
* Removal of duplex-parent simplex reads needs the `dx` tag, which BAM carries. FASTQ input without `dx` in the headers cannot be filtered this way (a warning is printed).
* `--option=value` works as well as `--option value`. A kit name without `--kit` (`... --keep-intermediate SQK-LSK114`) gives the hint "a kit name must follow --kit".
* Config search order: `-c FILE`, `$MEGANISEONT_CONFIG`, `./MEGANiseONT.conf`, `~/.config/MEGANiseONT/MEGANiseONT.conf`, `<bundle>/config/MEGANiseONT.conf`. Any setting: `--set KEY=VALUE`.

## Uninstall
```bash
./uninstall.sh --dry-run        # list what would be removed
./uninstall.sh                  # asks for confirmation (use --yes in scripts)
rm -rf /path/to/MEGANiseONT     # last step: delete the package folder itself
```
`uninstall.sh` removes only what `install.sh` created: everything in the install folder (`tools/` or your `--prefix`: the conda env, a private Miniforge, `pyenv/`, `dorado-*`, `Porechop-*`, `samtools-*`, `ncbi-blast-*`, `megan/`, downloaded archives and logs), a **named** conda env if you installed with `--env-name`, the `MEGANiseONT` link from `--link-bin` (only if it still points to this package), and `config/MEGANiseONT.conf` (`--keep-config` keeps it). `install.sh` writes a small record (`tools/.MEGANiseONT_install`) so the options do not have to be repeated.
**Not touched:** programs you pointed to with `--<tool>-path` / `--megan-dir`, a BLAST database made with `--with-nt DIR` (very large: delete that folder yourself), your result folders, conda/pip caches (`conda clean --all`). The script refuses to work on `/` or your home folder and shows the list before removing anything.

## Tests
```bash
bash tests/run_tests.sh        # pipelines, nested folders, crash retry, taxonomy: stand-in tools, no GPU/NCBI/MEGAN needed
bash tests/test_uninstall.sh   # install + uninstall with a stub conda
```
