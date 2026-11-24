#!/bin/bash
#SBATCH -J fecl2_hp
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=12:00:00
#SBATCH --output=fecl2_hp_%j.out
# FeCl2 self-consistent linear-response U (hp.x, ortho-atomic) in the P orbital state, AFM 6-atom cell, nosym.
# find_atpert = 4: both Fe perturbed (U(Fe1), U(Fe2) independent -> consistency check). Loop: U_in -> seeds (minority orbital control) -> lowest PP run -> scf fixed occ. (2-step) -> hp.x q1 -> U_out;
# until |dU| < 0.05 eV (max HPMAXIT). Then E_flip at U_LR (v1c seeds + a1g, D3), then q2 at the last U_in.
# Hard cap 12 h x 56 cores = 672 core-hours (estimate 150-600). Resumable: re-submit, finished runs are skipped.
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
fi
cd ${SLURM_SUBMIT_DIR:-.}
MPIRUN=${MPIRUN:-mpirun}; NK=${NK:-8}; UIN=${UIN:-4.50}; AP=${HPATPERT:-4}; Q1=${Q1:-"2 2 1"}; Q2=${Q2:-"3 3 1"}; X="python3 fecl2_hp.py"
run () { if [ -f $1/$2.out ] && grep -q "JOB DONE\|convergence NOT achieved" $1/$2.out; then return 0; fi
  local t0=$(date +%s); (cd $1 && $MPIRUN pw.x -nk $NK -in $2.in > $2.out 2>&1)
  echo "$1/$2 $(( $(date +%s) - t0 )) $(grep -c 'iteration #' $1/$2.out)" >> timing_hp.log; }
hp_one () {   # $1 U_in, $2 q mesh, $3 tag -> prints U_out (or an error word)
  local D=HP/U$1; $X seed $1 > /dev/null || { echo GENHATA; return; }
  for o in o22 o33; do run $D s_$o; done
  if ! $X pick $D > /dev/null; then
    for o in o23 o22r o33r; do run $D s_$o; $X pick $D > /dev/null && break; done; fi
  [ -s $D/pick.txt ] || { echo PPYOK; return; }
  local S=$(awk '{print $1}' $D/pick.txt) OD=tmp_hp
  if ! grep -qs "JOB DONE" $D/hpscf2.out; then
    (cd $D && rm -rf tmp_hp && cp -r tmp_$S tmp_hp && $MPIRUN pw.x -nk $NK -in hpscf2.in > hpscf2.out 2>&1); fi
  for d in $D/tmp_s_*; do [ "$d" = "$D/tmp_$S" ] || rm -rf $d; done
  $X chk $D || OD=tmp_$S            # fixed-occupation step failed or left the class -> hp.x on the smearing state
  if ! grep -qs "JOB DONE" $D/hp_$3.out; then local t0=$(date +%s)
    (cd $D && rm -rf $OD/HP && printf "&inputhp\n  prefix = 'hp'\n  outdir = './%s'\n  nq1 = %s, nq2 = %s, nq3 = %s\n  find_atpert = %s\n  conv_thr_chi = 1.0d-6\n  iverbosity = 2\n/\n" $OD $2 $AP > hp_$3.in \
      && $MPIRUN hp.x -nk $NK -in hp_$3.in > hp_$3.out 2>&1; cp hp.Hubbard_parameters.dat Hubbard_parameters_$3.dat 2>/dev/null)
    echo "$D/hp_$3 $(( $(date +%s) - t0 ))" >> timing_hp.log; fi
  $X uout $D $3
}
for it in $(seq 1 ${HPMAXIT:-5}); do
  ULAST=$UIN; UO=$(hp_one $UIN "$Q1" q1); echo "iter $it U_in=$UIN U_out=$UO $(date +%H:%M)"
  case $UO in [0-9]*) ;; *) echo "### HATA: $UO (HP/U$UIN: seeds.txt, chk.txt)"; exit 1 ;; esac
  python3 -c "import sys; sys.exit(0 if abs($UO-$UIN) < 0.05 else 1)" && break
  UIN=$(python3 -c "print('%.2f' % $UO)")
done
ULR=$(python3 -c "print('%.2f' % $UO)"); echo $ULR > u_lr.txt; echo "### U_LR = $ULR eV $(date +%H:%M)"
$X flip $ULR > /dev/null
for n in $($X list $ULR main); do run EG $n; rm -rf EG/tmp_$n; done
for n in $($X list $ULR fill); do run EG $n; rm -rf EG/tmp_$n; done
for n in c111_ud c111_uu; do run U$ULR $n; rm -rf U$ULR/tmp_$n; done
$X sum $ULR > fecl2_hp_ozet.txt 2>&1; grep "^eg   $ULR" fecl2_hp_ozet.txt
UO2=$(hp_one $ULAST "$Q2" q2); echo "q-convergence at U_in=$ULAST: U_out(q1)=$UO U_out(q2)=$UO2"
for d in HP/U*; do [ "$d" = "HP/U$ULAST" ] || rm -rf $d/tmp_*; done
case $UO2 in [0-9]*) rm -rf HP/U$ULAST/tmp_* ;; esac   # scratch (wavefunctions, dvscf) only after a successful q2
echo "### HP TAMAM $(date)"
