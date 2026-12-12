#!/usr/bin/env bash
# MEGANiseONT uninstaller - removes what ./install.sh put on your computer. No root needed.
#
# REMOVES   everything install.sh created in the install folder (default: tools/):
#             env/ (conda env), miniforge3/ (private Miniforge), pyenv/, dorado-*/, Porechop-*/, samtools-*/, ncbi-blast-*/, megan/,
#             downloaded archives, build logs, environment.generated.yml
#           a NAMED conda environment, if you installed with --env-name NAME
#           the 'MEGANiseONT' link made by --link-bin (only if it really points to this package)
#           config/MEGANiseONT.conf   (use --keep-config to keep your settings)
# KEEPS     a BLAST database downloaded with --with-nt DIR (it is huge: delete that folder yourself if you want it gone),
#           programs you pointed to with --<tool>-path, your results, and this package folder itself
#           (delete it yourself with `rm -rf <this folder>` as the last step)
set -uo pipefail

HERE="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
PREFIX="$HERE/tools"; ENV_NAME=""; LINK=""; KEEP_CONFIG=0; YES=0; DRY=0; LINK_DIR=""

usage() { cat <<EOT
Usage: ./uninstall.sh [options]

  --dry-run          only list what would be removed
  --yes              do not ask for confirmation
  --keep-config      keep config/MEGANiseONT.conf
  --prefix DIR       the folder given to install.sh with --prefix   (default: $PREFIX)
  --env-name NAME    named conda environment given to install.sh with --env-name   (recorded automatically)
  --link-bin DIR     folder given to install.sh with --link-bin                      (recorded automatically)
  -h, --help
EOT
}
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run) DRY=1; shift;; --yes|-y) YES=1; shift;; --keep-config) KEEP_CONFIG=1; shift;;
    --prefix) PREFIX="$(readlink -m "${2:?}")"; shift 2;;
    --env-name) ENV_NAME="${2:?}"; shift 2;;
    --link-bin) LINK_DIR="${2:?}"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "unknown option: $1" >&2; usage >&2; exit 1;;
  esac
done

case "$PREFIX" in ""|/|"$HOME"|"$HOME"/) echo "refusing to work on '$PREFIX'" >&2; exit 1;; esac

# what install.sh recorded
REC="$PREFIX/.MEGANiseONT_install"
if [ -f "$REC" ]; then
  [ -n "$ENV_NAME" ] || ENV_NAME="$(sed -n 's/^env_name=//p' "$REC" | tail -1)"
  [ -n "$LINK" ] || LINK="$(sed -n 's/^link_bin=//p' "$REC" | tail -1)"
fi
[ -z "$LINK_DIR" ] || LINK="$LINK_DIR/MEGANiseONT"

# only the items install.sh creates - the folder may be shared with other things
ITEMS=()
shopt -s nullglob
for x in "$PREFIX"/env "$PREFIX"/miniforge3 "$PREFIX"/miniforge.sh "$PREFIX"/pyenv "$PREFIX"/dorado-* "$PREFIX"/Porechop-* \
         "$PREFIX"/samtools-* "$PREFIX"/ncbi-blast-* "$PREFIX"/megan "$PREFIX"/MEGAN_Community_unix_*.sh "$PREFIX"/build_samtools.log "$PREFIX"/environment.generated.yml "$REC"; do
  [ -e "$x" ] && ITEMS+=("$x")
done
shopt -u nullglob
CONF="$HERE/config/MEGANiseONT.conf"

# a conda able to remove a named environment
CONDA=""
if [ -n "$ENV_NAME" ]; then
  for c in mamba micromamba conda; do command -v "$c" >/dev/null 2>&1 && { CONDA="$(command -v "$c")"; break; }; done
  [ -n "$CONDA" ] || { [ -x "$PREFIX/miniforge3/bin/conda" ] && CONDA="$PREFIX/miniforge3/bin/conda"; }
fi
LINK_OK=0
[ -n "$LINK" ] && [ -L "$LINK" ] && [ "$(readlink -f "$LINK")" = "$(readlink -f "$HERE/bin/MEGANiseONT")" ] && LINK_OK=1

echo "MEGANiseONT uninstall"
echo "  package folder : $HERE   (not removed)"
echo "  install folder : $PREFIX"
echo
echo "Will remove:"
n=0
for x in "${ITEMS[@]+"${ITEMS[@]}"}"; do printf '  %-10s %s\n' "$(du -sh "$x" 2>/dev/null | cut -f1)" "$x"; n=$((n+1)); done
[ -n "$ENV_NAME" ] && { echo "  conda env  $ENV_NAME  (conda env remove -n $ENV_NAME${CONDA:+, using $CONDA})"; n=$((n+1)); }
[ "$LINK_OK" = 1 ] && { echo "  link       $LINK"; n=$((n+1)); }
[ "$KEEP_CONFIG" = 0 ] && [ -f "$CONF" ] && { echo "  config     $CONF"; n=$((n+1)); }
[ -n "$LINK" ] && [ "$LINK_OK" = 0 ] && echo "  (the link $LINK is missing or does not point to this package - left alone)"
[ "$n" -gt 0 ] || { echo "  nothing to remove."; exit 0; }
echo
echo "Not touched: programs you gave with --<tool>-path (blast, megan ...), a BLAST database from --with-nt, your result folders, this package folder."

[ "$DRY" = 0 ] || { echo; echo "(dry run - nothing was removed)"; exit 0; }
if [ "$YES" = 0 ]; then
  if [ -t 0 ]; then printf '\nRemove all of the above? [y/N] '; read -r a || a=""; case "${a,,}" in y|yes) ;; *) echo "cancelled."; exit 1;; esac
  else echo; echo "not a terminal - nothing removed. Rerun with --yes to confirm."; exit 1; fi
fi

rc=0
if [ -n "$ENV_NAME" ]; then
  if [ -n "$CONDA" ]; then "$CONDA" env remove -n "$ENV_NAME" -y || { echo "could not remove conda env $ENV_NAME - remove it yourself: conda env remove -n $ENV_NAME" >&2; rc=1; }
  else echo "no conda found to remove the env '$ENV_NAME' - remove it yourself: conda env remove -n $ENV_NAME" >&2; rc=1; fi
fi
for x in "${ITEMS[@]+"${ITEMS[@]}"}"; do rm -rf "$x" || rc=1; done
rmdir "$PREFIX" 2>/dev/null || true                    # only if now empty
[ "$LINK_OK" = 1 ] && rm -f "$LINK"
[ "$KEEP_CONFIG" = 0 ] && rm -f "$CONF"

echo
if [ "$rc" = 0 ]; then echo "Removed."; else echo "Removed, with the problems above."; fi
echo "To delete the package itself:  rm -rf '$HERE'"
echo "Not removed (shared caches): conda/pip package caches - 'conda clean --all' frees them; dorado models downloaded with 'dorado download' stay where you saved them."
exit "$rc"
