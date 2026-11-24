#!/bin/bash
#SBATCH -J fecl2_prod
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=24:00:00
#SBATCH --array=1-4
#SBATCH --output=fecl2_prod_%A_%a.out
# FULL intralayer+interlayer mapping (26 configs, U = 4, 3, 5, 6). NOT part of the automatic chain:
# start only after test_ozet.txt shows that C3-broken configs converge in a well-defined orbital state.
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
fi
cd ${SLURM_SUBMIT_DIR:-.}
. ./fecl2_run.sh
grep -q "### S0 KONTROL OK" S0_ozet.txt 2>/dev/null || { echo "### S0 KONTROL OK YOK - uretim baslamaz"; exit 1; }
ULIST=(4.0 3.0 5.0 6.0)
U=${ULIST[$((${SLURM_ARRAY_TASK_ID:-1}-1))]}
mkdir -p P$U; cd P$U; [ -s configs.dat ] || python3 ../fecl2_gen.py prod $U .
for f in $(awk '!/^#/{print $2, $1}' configs.dat | sort -n -k1 | awk '{print $2}'); do run_one $f; done
echo "### PROD U=$U TAMAM $(date)"
