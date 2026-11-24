#!/bin/bash
#SBATCH -J fecl2_efg
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=0-06:00:00
#SBATCH --output=fecl2_efg_%j.out
# FeCl2 57Fe EFG per collinear DFT+U solution (fecl2_efg.py). Submit from FeCl2/efg/ in a clean shell:
#   sbatch fecl2_efg.sh                      (U = U_LR from ../u_lr.txt)
#   sbatch --export=ALL,EFG_U="4.47 4.0 3.0 5.0 6.0" fecl2_efg.sh     (optional U scan)
# pw.x, gipaw.x: self-built QE 7.2 + QE-GIPAW 7.2 (FeF2 efg_build.sh, 17.11.2026); ld1.x and numpy runtime from the modules.
export OMP_NUM_THREADS=1
module unuse /arf/sw/modulefiles/comp/oneapi/2023-modules > /dev/null 2>&1
module purge
module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0 > /dev/null 2>&1
cd ${SLURM_SUBMIT_DIR:-.}
S=${QE_SELF:-/arf/scratch/nparan/src}
G=$(find $S/qe-gipaw-7.2 -name gipaw.x -type f 2>/dev/null | head -1)
[ -x "$G" ] && [ -x $S/qe-7.2/bin/pw.x ] || { echo "### GIPAW/PW YOK ($S)"; exit 1; }
command -v ld1.x > /dev/null || { echo "### LD1 YOK"; exit 1; }
python3 -c "import numpy" || { echo "### NUMPY YUKLENEMEDI"; exit 1; }
export PATH=$(dirname $G):$S/qe-7.2/bin:$PATH MPIRUN=mpirun NK=8
echo "pw.x $(which pw.x)  gipaw.x $(which gipaw.x)  ld1.x $(which ld1.x)"
for f in ../fecl2_eg.py ../fecl2_gen.py ../settings.txt ../u_lr.txt; do [ -s $f ] || { echo "### YOK: $f"; exit 1; }; done
UL=${EFG_U:-$(cat ../u_lr.txt)}; echo "Basladi: $(date)  U = $UL"
python3 fecl2_efg.py prep || exit 1
for U in $UL; do python3 fecl2_efg.py run $U; done
python3 fecl2_efg.py sum > /dev/null
echo "### EFG TAMAM $(date)"
