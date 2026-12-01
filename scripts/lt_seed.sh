#!/bin/bash
#SBATCH -J s1_lt
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=02:00:00
#SBATCH --output=s1_lt_%j.out
# FeCl2 S1b: 4.2 K lattice, FM P-P partner for lt_afm (P-P). Seeds o33, o23, o22r, o33r from lt_fm.in (o22 -> QQ).
# Cleanup: wavefunctions only, after a converged run (nothing else uses them).
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge; module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0; fi
cd ${SLURM_SUBMIT_DIR:-.}/S1/STR || exit 1
python3 - << 'PY'
import re
t = open("lt_fm.in").read(); old = "".join(re.findall(r"  starting_ns_eigenvalue.*\n", t))
for i1, i2, rob in ((3, 3, 0), (2, 3, 0), (2, 2, 1), (3, 3, 1)):
    n = "lt_fm_o%d%d%s" % (i1, i2, "r" if rob else "")
    ns = "".join("  starting_ns_eigenvalue(%d,2,%d) = %s\n" % (m, it, "1.0" if m == i else "0.0") for it, i in ((1, i1), (2, i2)) for m in range(1, 6))
    s = t.replace(old, ns).replace("prefix = 'lt_fm'", "prefix = '%s'" % n).replace("outdir = './tmp_lt_fm'", "outdir = './tmp_%s'" % n)
    if rob: s = s.replace("&ELECTRONS", "&ELECTRONS\n  diagonalization = 'cg'\n  mixing_ndim = 12").replace("mixing_beta = 0.3", "mixing_beta = 0.2")
    open(n + ".in", "w").write(s)
PY
for n in lt_fm_o33 lt_fm_o23 lt_fm_o22r lt_fm_o33r; do
  grep -qs "JOB DONE" $n.out || ${MPIRUN:-mpirun} pw.x -nk ${NK:-8} -in $n.in > $n.out 2>&1
  grep -q "convergence has been achieved" $n.out && find tmp_$n \( -name '*.wfc*' -o -name 'wfc*.dat' -o -name 'wfc*.hdf5' \) -delete
done
echo "### S1 lt TAMAM $(date)"
