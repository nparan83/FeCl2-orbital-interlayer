#!/bin/bash
#SBATCH -J fecl2_test
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=20:00:00
#SBATCH --output=fecl2_test_%j.out
# U=4 tests that decide the intralayer route: (a) no-SOC C3-broken configs, (b) noncollinear + SOC set.
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
fi
cd ${SLURM_SUBMIT_DIR:-.}
. ./fecl2_run.sh
grep -q "### S0 KONTROL OK" S0_ozet.txt 2>/dev/null || { echo "### S0 KONTROL OK YOK"; exit 1; }
z=$(grep '^z=' settings.txt | cut -d= -f2)
python3 fecl2_gen.py stage diag 4.0 $z S0 > /dev/null
python3 fecl2_gen.py stage soc 4.0 $z S0 > /dev/null
cd S0; for n in c211_uuud c211_uudd c311_uuuuud; do NORETRY=1 run_one $n; done
for n in soc_afm_z soc_fm_z soc_afm_x soc_afm_zk soc_fm_zk soc_c211_uuud_z; do NORETRY=1 run_one $n; done; cd ..
{ echo "== diag"; python3 fecl2_decide.py diag; echo "== soc"; python3 fecl2_decide.py soc; } > test_ozet.txt 2>&1; cat test_ozet.txt
echo "### TEST TAMAM $(date)"
