cd /arf/scratch/nparan/FeCl2 || exit 1
set +H; R=repo_calc; rm -rf $R; mkdir -p $R
SKIP=' kaynak_rev repo_calc pseudo src '
ex() { find "$@" -type f -size -30M ! -path '*.save/*' ! -path '*/tmp/*' ! -path '*/out/*' \
  ! -name '*.wfc*' ! -name '*.mix*' ! -name '*.hub*' ! -name '*.UPF' ! -name '*.tar.gz' ! -name '*.tgz'; }
for d in */; do d=${d%/}
  case "$SKIP" in *" $d "*) continue;; esac
  ex "$d" > $R/l_$d.txt
  [ -s $R/l_$d.txt ] && tar czf $R/$d.tar.gz -T $R/l_$d.txt
  find "$d" -type f -size +30M ! -path '*.save/*' ! -name '*.wfc*' >> $R/atlanan_buyuk.txt
done
find . -maxdepth 1 -type f -size -30M ! -name '*.tar.gz' ! -name '*.tgz' > $R/l_top.txt
tar czf $R/top_level.tar.gz -T $R/l_top.txt
cd $R && md5sum *.tar.gz > MD5.txt && du -ch *.tar.gz | sort -h | tail -25
echo "--- 30 MB'dan buyuk atlanan:"; wc -l < atlanan_buyuk.txt; head -5 atlanan_buyuk.txt
cd .. && tar cf FeCl2_repo_calc.tar $R/*.tar.gz $R/MD5.txt $R/atlanan_buyuk.txt && ls -lh FeCl2_repo_calc.tar
