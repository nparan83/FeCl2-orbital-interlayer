# fecl2_setup.sh - pseudopotentials for FeCl2 (PSlibrary PAW, scalar- and fully-relativistic). Login node, once. ASCII only.
# Fe scalar-rel: reuse the FeF2/LNMO copy if present (same file name); everything else: ld1.x from the PSlibrary input.
cd /arf/scratch/nparan/FeCl2 && mkdir -p pseudo && cd pseudo
for d in ../../FeF2/pseudo ../../lnmo/pseudo; do [ -s Fe.pbe-spn-kjpaw_psl.0.2.1.UPF ] || cp $d/Fe.pbe-spn-kjpaw_psl.0.2.1.UPF . 2>/dev/null; done
module purge; module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0
[ -d pslibrary ] || git clone -q --depth 1 https://github.com/dalcorso/pslibrary.git
for spec in "pbe 1 Cl n 0.3.0" "pbe 1 Fe spn 0.2.1" "rel-pbe 2 Cl n 0.3.0" "rel-pbe 2 Fe spn 0.2.1"; do
  set -- $spec; p=$3.$1-$4-kjpaw_psl.$5
  [ -s $p.UPF ] && continue
  awk -v pat="cat > $3.\$fct-$4-kjpaw_psl.$5.in << EOF" 'index($0,pat)==1{f=1} f{print} f&&/^EOF$/{exit}' pslibrary/paw_ps_collection.job \
    | sed "s/\$fct/$1/g; s/\$nrel/$2/g; s/\$gfun/PBE/g" > gen_$p.sh
  bash gen_$p.sh && ld1.x < $p.in > $p.ld1.out 2>&1
done
ls -la *.UPF; grep -H "Suggested minimum cutoff" *.UPF
