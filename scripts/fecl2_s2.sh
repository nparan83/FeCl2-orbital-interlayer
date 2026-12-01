#!/bin/bash
#SBATCH -J fecl2_s2
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=1-00:00:00
#SBATCH --output=fecl2_s2_%j.out
# FeCl2 stage 2a: self-consistent DFT+U+V (hp.x, Fe 3d - Cl 3p), P-P AFM, then E_flip at the converged U, V (D3),
# then q 2x2x2 check of U, V. Loop: card_k -> seeds -> lowest PP -> fixed-occ scf -> hp.x q 2x2x1 -> card_k+1, until
# max |dU|,|dV| < 0.05 eV (S2MAXIT, default 5). Resumable (finished runs skipped). Cleanup = wavefunctions only, after
# convergence and after the last step that uses them; on failure / time-out nothing is deleted.
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge; module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0; fi
cd ${SLURM_SUBMIT_DIR:-.}; R=$PWD; MPI=${MPIRUN:-mpirun}; NK=${NK:-8}; X="python3 $R/fecl2_s2.py"; UV=S2/UV
Q1=${Q1:-"2 2 1"}; Q2=${Q2:-"2 2 2"}; U0=${U0:-4.47}
done_ () { [ -f $1 ] && grep -q "JOB DONE" $1; }
conv () { grep -q "convergence has been achieved" $1 2>/dev/null; }
wclean () { [ -d "$1" ] && find "$1" \( -name '*.wfc*' -o -name 'wfc*.dat' -o -name 'wfc*.hdf5' \) -delete; }
pw () { done_ $1.out || { t0=$(date +%s); $MPI pw.x -nk $NK -in $1.in > $1.out 2>&1; echo "$PWD/$1 $(( $(date +%s)-t0 )) s" >> $R/timing_s2.log; }; }
hp () {  # $1 outdir, $2 tag, $3 q mesh  (in the current directory)
  done_ hp_$2.out && return 0
  if [ "$2" = q2 ] && [ -d $1/HP ] && [ ! -d $1/HP_q1 ]; then mv $1/HP $1/HP_q1; else rm -rf $1/HP; fi   # keep q1 response files
  printf "&inputhp\n  prefix = 'hp'\n  outdir = './%s'\n  nq1 = %s, nq2 = %s, nq3 = %s\n  find_atpert = 4\n  conv_thr_chi = %s\n  iverbosity = 2\n/\n" $1 $3 ${CHI:-1.0d-6} > hp_$2.in
  t0=$(date +%s); $MPI hp.x -nk $NK -in hp_$2.in > hp_$2.out 2>&1; echo "$PWD/hp_$2 $(( $(date +%s)-t0 )) s" >> $R/timing_s2.log
  done_ hp_$2.out && cp HUBBARD.dat HUBBARD_$2.dat && cp hp.Hubbard_parameters.dat Hubbard_parameters_$2.dat; }
one_it () {  # $1 k: card_{k-1} -> it$k -> card_k ; echoes the outdir used by hp.x, or an error word
  local D=$UV/it$1; $X gen $D $UV/card_$(( $1 - 1 )).txt || { echo GENHATA; return; }
  cd $R/$D; for o in o22 o33; do pw s_$o; done
  if ! (cd $R && $X pick $D > /dev/null); then
    for o in o23 o22r o33r; do pw s_$o; (cd $R && $X pick $D > /dev/null) && break; done; fi
  [ -s pick.txt ] || { cd $R; echo PPYOK; return; }
  local S=$(awk '{print $1}' pick.txt) OD=tmp_hp
  done_ hpscf2.out || { rm -rf tmp_hp; cp -r tmp_$S tmp_hp; $MPI pw.x -nk $NK -in hpscf2.in > hpscf2.out 2>&1; }
  (cd $R && $X chk $D > /dev/null) || OD=tmp_$S       # fixed occupations failed / left PP -> hp.x on the smearing state
  for d in tmp_s_*; do [ "$d" = "$OD" ] || wclean $d; done
  hp $OD q1 "$Q1"; cd $R
  done_ $D/hp_q1.out || { echo HPHATA; return; }
  $X next $D $UV/card_$1.txt > $D/card_out.txt || { echo NEXTHATA; return; }
  echo $OD; }
[ -f $UV/card_0.txt ] || $X card0 $U0 $UV/card_0.txt
CONV=0; for k in $(seq 1 ${S2MAXIT:-5}); do
  OD=$(one_it $k); echo "iter $k [$OD] $(cat $UV/it$k/card_out.txt 2>/dev/null) $(date +%H:%M)"
  case $OD in tmp_*) ;; *) echo "### HATA: $OD ($UV/it$k: seeds.txt, chk.txt, hp_q1.out)"; exit 1 ;; esac
  [ $k -gt 1 ] && for d in $UV/it$(( k - 1 ))/tmp_*; do wclean $d; done      # previous iteration no longer needed
  $X dU $UV/card_$(( k - 1 )).txt $UV/card_$k.txt && { CONV=1; break; }
done
cp $UV/card_$k.txt $UV/card_final.txt
[ $CONV = 1 ] && echo "### U+V oz-tutarli: iter $k" || echo "### UYARI: S2MAXIT=$k icinde |dU,dV| < 0.05 eV olmadi; son kart ile devam"
# --- E_flip at the converged U, V (production D3 inputs, all v1c seeds incl. a1g)
cd $R; for n in $($X flip $UV/card_final.txt); do cd $R/S2/FLIP; pw $n; conv $n.out && wclean tmp_$n; done; cd $R
$X sum > /dev/null 2>&1; grep "E_flip" s2_ozet.txt
# --- q 2x2x2 check at the last iteration (uses its ground state), then clean it
[ "$Q2" = none ] || { cd $R/$UV/it$k; hp $OD q2 "$Q2"; cd $R; }
done_ $UV/it$k/hp_q2.out && { $X qcmp $UV/it$k > /dev/null; for d in $UV/it$k/tmp_*; do wclean $d; done; }
$X sum > /dev/null 2>&1; echo "### S2 TAMAM $(date)"
