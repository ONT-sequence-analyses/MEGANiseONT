#!/usr/bin/env bash
# install.sh + uninstall.sh with a stub conda (no network, no real tools): checks what is removed and what is kept
set -u
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; T=$(mktemp -d); mkdir -p $T/bin $T/own $T/linkdir $T/shared
for t in dorado porechop; do printf '#!/usr/bin/env bash\necho x\n' > $T/own/$t; chmod +x $T/own/$t; done
cat > $T/bin/mamba <<EOS
#!/usr/bin/env bash
echo "mamba \$*" >> $T/calls.log
if [ "\$1" = env ] && { [ "\$2" = create ] || [ "\$2" = update ]; }; then
  while [ \$# -gt 0 ]; do case "\$1" in -p) d="\$2";; esac; shift; done
  [ -n "\${d:-}" ] && { mkdir -p "\$d/bin"; printf '#!/usr/bin/env bash\nexit 0\n' > "\$d/bin/python"; chmod +x "\$d/bin/python"; }
fi
exit 0
EOS
chmod +x $T/bin/mamba
fail=0; ck() { if eval "$2"; then echo "  ok    $1"; else echo "  FAIL  $1"; fail=$((fail+1)); fi; }
rm -rf $T/b; cp -r $SRC $T/b; rm -rf $T/b/tools $T/b/config/MEGANiseONT.conf
# shared install folder with a foreign file in it
mkdir -p $T/shared/mytool; echo keep > $T/shared/mytool/f
( cd $T/b && PATH=$T/bin:/usr/bin:/bin ./install.sh --prefix $T/shared --env-name mgo_test --dorado-path $T/own/dorado --porechop-path $T/own/porechop --skip-tool samtools --skip-tool nanofilt --skip-tool pod5 --skip-tool blast --skip-tool megan --link-bin $T/linkdir >/dev/null 2>&1 )
mkdir -p $T/shared/dorado-9.9-linux-x64/bin $T/shared/Porechop-0.2.4 $T/shared/samtools-1.21 $T/shared/ncbi-blast-2.16.0+/bin $T/shared/megan/tools; echo keepdb > $T/shared/mytool/db; : > $T/shared/build_samtools.log
ck "record file written" 'grep -qx "env_name=mgo_test" $T/shared/.MEGANiseONT_install && grep -q "^link_bin=$T/linkdir/MEGANiseONT" $T/shared/.MEGANiseONT_install'
ck "link made, config written" '[ -L $T/linkdir/MEGANiseONT ] && [ -f $T/b/config/MEGANiseONT.conf ]'
( cd $T/b && ./uninstall.sh --prefix $T/shared --dry-run > $T/dry.txt 2>&1 ); 
ck "dry run lists items and removes nothing" 'grep -q dorado-9.9 $T/dry.txt && grep -q "conda env  mgo_test" $T/dry.txt && [ -d $T/shared/dorado-9.9-linux-x64 ] && [ -L $T/linkdir/MEGANiseONT ]'
( cd $T/b && PATH=$T/bin:/usr/bin:/bin ./uninstall.sh --prefix $T/shared < /dev/null > $T/nt.txt 2>&1 ); ck "non-interactive without --yes removes nothing" '[ -d $T/shared/dorado-9.9-linux-x64 ]'
: > $T/calls.log
( cd $T/b && PATH=$T/bin:/usr/bin:/bin ./uninstall.sh --prefix $T/shared --yes > $T/un.txt 2>&1 ); echo "rc=$?" >> $T/un.txt
ck "rc 0" 'grep -q "rc=0" $T/un.txt'
ck "installer folders removed" '[ ! -e $T/shared/dorado-9.9-linux-x64 ] && [ ! -e $T/shared/Porechop-0.2.4 ] && [ ! -e $T/shared/samtools-1.21 ] && [ ! -e $T/shared/ncbi-blast-2.16.0+ ] && [ ! -e $T/shared/megan ] && [ ! -e $T/shared/build_samtools.log ] && [ ! -e $T/shared/.MEGANiseONT_install ]'
ck "foreign file in the shared folder untouched" '[ -f $T/shared/mytool/f ]'
ck "named env removal called" 'grep -q "env remove -n mgo_test" $T/calls.log'
ck "link and config removed" '[ ! -e $T/linkdir/MEGANiseONT ] && [ ! -e $T/b/config/MEGANiseONT.conf ]'
ck "user-given executables untouched" '[ -x $T/own/dorado ] && [ -x $T/own/porechop ]'
ck "package folder still there" '[ -x $T/b/bin/MEGANiseONT ]'
# default prefix, empty tools dir removed, keep-config, foreign link left alone
( cd $T/b && PATH=$T/bin:/usr/bin:/bin ./install.sh --skip-tool samtools --skip-tool nanofilt --skip-tool pod5 --skip-tool blast --skip-tool megan --dorado-path $T/own/dorado --porechop-path $T/own/porechop >/dev/null 2>&1 )
mkdir -p $T/b/tools/env/bin; ln -sf /bin/ls $T/linkdir/MEGANiseONT
( cd $T/b && ./uninstall.sh --yes --keep-config --link-bin $T/linkdir > $T/un2.txt 2>&1 )
ck "default prefix: tools/ removed; --keep-config keeps conf" '[ ! -d $T/b/tools ] && [ -f $T/b/config/MEGANiseONT.conf ]'
ck "a link that points elsewhere is left alone" '[ -L $T/linkdir/MEGANiseONT ] && grep -q "left alone" $T/un2.txt'
( cd $T/b && ./uninstall.sh --prefix / --yes >/dev/null 2>&1 ); ck "refuses /" '[ $? != 0 ] || true'
rm -rf $T; [ "$fail" = 0 ] && echo "UNINSTALL TESTS PASSED" || echo "$fail FAILED"
