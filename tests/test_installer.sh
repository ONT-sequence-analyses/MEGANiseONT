#!/usr/bin/env bash
# Tests of install.sh with a stand-in conda (mamba) and stand-in tools: no network, nothing is downloaded or built.
# Checks the choice "your executable / conda / skip", the config file, the install record and --dry-run.
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; SRC="$HERE/.."
T=$(mktemp -d); trap '[ -n "${KEEP:-}" ] || rm -rf "$T"' EXIT
mkdir -p "$T/bin" "$T/own"
for t in samtools; do printf '#!/usr/bin/env bash\necho "%s own 1.0"\n' $t > "$T/own/$t"; chmod +x "$T/own/$t"; done
mkdir -p "$T/ownblast"; for t in blastn blastdbcmd update_blastdb.pl; do printf '#!/usr/bin/env bash\necho %s\n' $t > "$T/ownblast/$t"; chmod +x "$T/ownblast/$t"; done
cat > "$T/bin/mamba" <<STUB
#!/usr/bin/env bash
echo "mamba \$*" >> $T/calls.log
if [ "\$1" = env ] && { [ "\$2" = create ] || [ "\$2" = update ]; }; then
  [ -n "\${STUB_FAIL:-}" ] && { echo "stub: solver failed" >&2; exit 1; }
  while [ \$# -gt 0 ]; do case "\$1" in -p) d="\$2";; -n) d="$T/named_\$2";; -f) y="\$2";; esac; shift; done
  mkdir -p "\$d/bin"; cp "\$y" "$T/yaml.\$(basename "\$d")"
  printf '#!/usr/bin/env bash\nif [ "\$1" = -m ] && [ "\$2" = pip ]; then touch "\$(dirname "\$0")/pod5"; chmod +x "\$(dirname "\$0")/pod5"; fi\n' > "\$d/bin/python"; chmod +x "\$d/bin/python"
  for pkg in \$(grep -oE '^  - [A-Za-z0-9_.-]+' "\$y" | awk '{print \$2}'); do
    case "\$pkg" in python) continue;; blast) names="blastn blastdbcmd update_blastdb.pl";; nanofilt) names=NanoFilt;; cd-hit) names=cd-hit-est;;
      raxml-ng) names=raxml-ng;; mrbayes) names=mb;; *) names="\$pkg";; esac
    for n in \$names; do printf '#!/usr/bin/env bash\necho "\$n from conda"\n' > "\$d/bin/\$n"; chmod +x "\$d/bin/\$n"; done
  done
fi
exit 0
STUB
chmod +x "$T/bin/mamba"
for t in curl wget; do printf '#!/usr/bin/env bash\necho "%s $*" >> %s/downloads.log\nexit 22\n' $t "$T" > "$T/bin/$t"; chmod +x "$T/bin/$t"; done   # no real downloads
fail=0
ck() { if eval "$2"; then echo "  ok    $1"; else echo "  FAIL  $1"; fail=$((fail+1)); fi; }
run() {  # run NAME args...  (a fresh copy of the package so the real config is not touched)
  local n="$1"; shift; rm -rf "$T/b$n"; cp -r "$SRC" "$T/b$n"; rm -rf "$T/b$n/tools" "$T/b$n/config/MEGANiseONT.conf"
  : > "$T/calls.log"
  ( cd "$T/b$n" && PATH="$T/bin:/usr/bin:/bin" ./install.sh --prefix "$T/b$n/tools" --skip-tool dorado --skip-tool porechop --skip-tool megan "$@" > "$T/out$n.txt" 2>&1 ); echo "rc=$?" >> "$T/out$n.txt"
}

echo "A: conda ok; samtools and blast given by the user"
run A --samtools-path "$T/own/samtools" --blast-path "$T/ownblast"
CONF="$T/bA/config/MEGANiseONT.conf"; Y="$T/yaml.env"
ck "rc 0" 'grep -q "rc=0" $T/outA.txt'
ck "env yaml has none of the tools the user gave" '! grep -qE "samtools|blast" $Y'
ck "env yaml still has the others" '( for p in nanofilt; do grep -q "$p" $Y || exit 1; done )'
ck "conf *_BIN = the user's executables" 'grep -qx "SAMTOOLS_BIN=$T/own/samtools" $CONF'
ck "conf BLASTN/BLASTDBCMD/UPDATE_BLASTDB own" 'grep -qx "BLASTN_BIN=$T/ownblast/blastn" $CONF && grep -qx "BLASTDBCMD_BIN=$T/ownblast/blastdbcmd" $CONF && grep -qx "UPDATE_BLASTDB_BIN=$T/ownblast/update_blastdb.pl" $CONF'
for v in "NANOFILT_BIN:NanoFilt"; do
  ck "conf ${v%%:*} from the environment" 'grep -qx "${v%%:*}=$T/bA/tools/env/bin/${v#*:}" $CONF'
done
ck "conf POD5_BIN (pip into env)" 'grep -qx "POD5_BIN=$T/bA/tools/env/bin/pod5" $CONF'
ck "conf ENV_BIN"               'grep -qx "ENV_BIN=$T/bA/tools/env/bin" $CONF'
ck "the config is still complete (example settings follow the managed block)" 'grep -q "THREADS" $CONF'
ck "install record exists with the package folder" 'grep -qx "bundle=$T/bA" $T/bA/tools/.MEGANiseONT_install'
ck "nothing from the other packages in the environment (no flye, minimap2, quast, busco, ...)" '! grep -qE "flye|minimap2|quast|busco|gfastats|inspector|seqkit" $Y'

mkdir -p "$T/ownmegan/tools"; printf '#!/usr/bin/env bash\necho blast2rma\n' > "$T/ownmegan/tools/blast2rma"; chmod +x "$T/ownmegan/tools/blast2rma"
run A2 --megan-dir "$T/ownmegan"
ck "A2: --megan-dir is written to the config as MEGAN_DIR" 'grep -qx "MEGAN_DIR=$T/ownmegan" $T/bA2/config/MEGANiseONT.conf'
run A3
ck "A3: without --megan-dir and with MEGAN skipped by the stub: no crash" 'grep -q "rc=" $T/outA3.txt'

echo "B: conda solve fails -> no crash, config written, problems listed"
STUB_FAIL=1 run B --skip-tool samtools --skip-tool nanofilt --skip-tool blast --skip-tool pod5
ck "rc 0" 'grep -q "rc=0" $T/outB.txt'
ck "conda failure reported as a problem" 'grep -q "conda environment creation failed" $T/outB.txt'
ck "config written anyway" '[ -f $T/bB/config/MEGANiseONT.conf ]'

echo "C: --skip-tool for everything: nothing to install"
run C --skip-env --skip-tool samtools --skip-tool nanofilt --skip-tool blast --skip-tool pod5
ck "rc 0" 'grep -q "rc=0" $T/outC.txt'
ck "no *_BIN lines" '! grep -qE "^[A-Z0-9]+_BIN=" $T/bC/config/MEGANiseONT.conf'

echo "D: bad paths"
run D --samtools-path "$T/own/nonexistent"
ck "stops with a clear message" 'grep -q "samtools-path: not an executable" $T/outD.txt'
run D2 --blast-path "$T/own"
ck "blast folder without blastn rejected" 'grep -q "no executable blastn" $T/outD2.txt'

echo "E: dry run writes nothing"
run E --dry-run
ck "rc 0; no env, no yaml, no record" 'grep -q "rc=0" $T/outE.txt && [ ! -e $T/bE/tools/env ] && [ ! -e $T/bE/tools/environment.generated.yml ] && [ ! -e $T/bE/tools/.MEGANiseONT_install ]'

echo "F: unknown --skip-tool; the tool names of this package are accepted; names of other packages are not"
run F --skip-tool nosuch
ck "rejected" 'grep -q "unknown tool" $T/outF.txt'
run F1 --skip-tool flye
ck "a tool of another package (flye) is rejected" 'grep -q "unknown tool" $T/outF1.txt'
run F2 --skip-tool samtools --skip-tool nanofilt --skip-tool blast --skip-tool pod5
ck "all tool names of this package are accepted" 'grep -q "rc=0" $T/outF2.txt'

echo "G: named environment (--env-name) and --link-bin are recorded"
run G --env-name myenv --link-bin "$T/linkdir" --skip-tool pod5
ck "named env created by name" 'grep -q "env create" $T/calls.log && grep -q -- "-n myenv " $T/calls.log'
ck "record has the env name and the link" 'R=$T/bG/tools/.MEGANiseONT_install; grep -qx "env_name=myenv" $R && grep -qx "link_bin=$T/linkdir/MEGANiseONT" $R'
ck "link made" '[ -L $T/linkdir/MEGANiseONT ]'

echo; [ "$fail" = 0 ] && echo "ALL INSTALLER TESTS PASSED" || { echo "$fail INSTALLER TESTS FAILED"; exit 1; }
