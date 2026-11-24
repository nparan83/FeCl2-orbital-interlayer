#!/bin/bash
#SBATCH -J fecl2_s0
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=16:00:00
#SBATCH --output=fecl2_s0_%j.out
# Step 0 (U=4): orbital scan at exp. z -> relax Cl z (chosen orbital) -> cutoff/k -> commensurate + z checks.
# Each stage writes its decision to settings.txt (fecl2_decide.py); any failure stops the chain (exit 1).
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
fi
cd ${SLURM_SUBMIT_DIR:-.}
. ./fecl2_run.sh
python3 -c "import numpy" || { echo "### NUMPY YOK"; exit 1; }
for p in Fe.pbe-spn Cl.pbe-n Fe.rel-pbe-spn Cl.rel-pbe-n; do ls pseudo/$p-kjpaw_psl.*.UPF > /dev/null || { echo "### PSEUDO YOK: $p"; exit 1; }; done
U0=4.0
python3 fecl2_gen.py stage orb $U0 0.2543 S0 > /dev/null
cd S0; for n in orb1_afm orb1_fm orb2_afm orb2_fm orb3_afm orb3_fm orb4_afm orb4_fm orb5_afm orb5_fm orb0_afm orb0_fm; do NORETRY=1 run_one $n; done
for n in orb1n_afm orb2n_afm orb3n_afm orb4n_afm orb5n_afm; do NORETRY=1 run_one $n; done; cd ..
python3 fecl2_decide.py orb || exit 1
python3 fecl2_gen.py stage relax $U0 0.2543 S0 > /dev/null
cd S0; run_one relax_d3; run_one relax_nod3; cd ..
python3 fecl2_decide.py relax || exit 1
z=$(grep '^z=' settings.txt | cut -d= -f2)
python3 fecl2_gen.py stage conv $U0 $z S0 > /dev/null
cd S0; for n in cv_e90_afm cv_e90_fm cv_e70_afm cv_e70_fm cv_e110_afm cv_e110_fm cv_k6_afm cv_k6_fm cv_k18_afm cv_k18_fm; do run_one $n; done; cd ..
python3 fecl2_decide.py conv || exit 1
python3 fecl2_gen.py stage chk $U0 $z S0 > /dev/null
cd S0; for n in chk111_afm chk111_fm chk112_afm chk112_fm zexp_afm zexp_fm; do run_one $n; done; cd ..
{ for m in orb relax conv chk; do echo "== $m"; python3 fecl2_decide.py $m; done; } > S0_ozet.txt 2>&1
cat S0_ozet.txt
grep -q "### S0 KONTROL OK" S0_ozet.txt || exit 1
echo "### S0 TAMAM $(date)"
