cd /arf/scratch/nparan/FeCl2 || exit 1
set +H; R=kaynak_rev; rm -rf $R; mkdir -p $R/raw
find . -path ./$R -prune -o -type f \( -name '*ozet*.txt' -o -name 'hp_scf.dat' \
  -o -name 'efg_sum.txt' -o -name 'lz_*.txt' -o -name 'soc_tani.txt' -o -name 'settings.txt' \
  -o -name 'u_lr.txt' -o -name '*gap*.txt' \) -size -5M -print > $R/liste.txt
find . -path ./$R -prune -o -type f -name '*.in' \( -path '*S0*' -o -path '*SOC2*' \
  -o -path '*efg*' -o -path '*EG*' -o -path '*U4.47*' -o -path '*hp*' \) -print | head -400 >> $R/liste.txt
for f in $(find . -path ./$R -prune -o -type f -name '*.out' -print); do
  echo "=== $f"
  grep -E '^!|total magnetization|absolute magnetization|smearing contrib|highest occupied|Fermi energy|JOB DONE|convergence has been achieved|Hubbard U|U\(' "$f" | tail -12
done > $R/raw/tum_ciktilar_ozet.txt 2>/dev/null
tar czf $R/kaynak.tgz -T $R/liste.txt $R/raw 2>$R/tar_hata.txt
wc -l $R/liste.txt; du -h $R/kaynak.tgz; head -3 $R/tar_hata.txt
md5sum $R/kaynak.tgz
