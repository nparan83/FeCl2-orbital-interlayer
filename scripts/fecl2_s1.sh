#!/bin/bash
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=12:00:00
#SBATCH --output=fecl2_s1_%x_%j.out
# FeCl2 stage-1 controls (JPCM review). PART = soc | k12 | nsy | hp | str  (sbatch -J s1_PART --export=ALL,PART=...).
# Resumable: finished runs (JOB DONE) are skipped. Cleanup = wavefunctions only, after convergence AND after the last step
# that uses them (projwfc / hp.x); on failure or time-out nothing is deleted. Charge density, xml, logs, dvscf are kept.
export OMP_NUM_THREADS=1
if [ -z "$LOCALTEST" ]; then
module purge; module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0; fi
cd ${SLURM_SUBMIT_DIR:-.}; R=$PWD; MPI=${MPIRUN:-mpirun}; NK=${NK:-8}; X="python3 $R/fecl2_s1.py"
done_ () { [ -f $1 ] && grep -q "JOB DONE" $1; }
conv () { grep -q "convergence has been achieved\|bfgs converged\|End of BFGS" $1 2>/dev/null; }
wclean () { [ -d "$1" ] && find "$1" \( -name '*.wfc*' -o -name 'wfc*.dat' -o -name 'wfc*.hdf5' \) -delete; echo "temizlik: $1 wfc"; }
pw () { done_ $1.out || { t0=$(date +%s); $MPI pw.x -nk $NK -in $1.in > $1.out 2>&1; echo "$PWD/$1 $(( $(date +%s)-t0 )) s" >> $R/timing_s1.log; }; }
soc_one () {  # $1 name, $2 1 = projwfc (L_z) after scf
  pw $1; conv $1.out || { echo "### $1 YAKINSAMADI (tmp korundu)"; return; }
  python3 $R/soc_gap.py $1.out > gap_$1.txt 2>&1
  if [ "$2" = 1 ]; then
    printf "&projwfc\n  prefix = '%s'\n  outdir = './tmp_%s'\n  filpdos = 'pj_%s'\n  degauss = 0.002\n  DeltaE = 0.01\n/\n" $1 $1 $1 > pj_$1.in
    done_ pj_$1.out || $MPI projwfc.x -nk $NK -in pj_$1.in > pj_$1.out 2>&1
    done_ pj_$1.out && { python3 $R/fecl2_lz.py $1.out pj_$1 > lz_$1.txt; wclean tmp_$1; } || echo "### projwfc $1 BASARISIZ (tmp korundu)"
  else wclean tmp_$1; fi; }
hpstate () {  # $1 dir, $2 class (a1g|PP), $3.. q tags "q1:2 2 1" "qz:2 2 2"
  local D=$1 C=$2; shift 2; cd $R/$D
  for f in s_*.in; do pw ${f%.in}; done
  (cd $R && $X pick $D $C > /dev/null) || { echo "### $D: $C tohumu yok (seeds.txt)"; cd $R; return; }
  local S=$(awk '{print $1}' pick.txt) OD=tmp_hp
  done_ hpscf2.out || { rm -rf tmp_hp; cp -r tmp_$S tmp_hp; $MPI pw.x -nk $NK -in hpscf2.in > hpscf2.out 2>&1; }
  (cd $R && $X chk $D) || OD=tmp_$S
  for qq in "$@"; do local tg=${qq%%:*} q=${qq#*:}
    done_ hp_$tg.out && continue; rm -rf $OD/HP
    printf "&inputhp\n  prefix = 'hp'\n  outdir = './%s'\n  nq1 = %s, nq2 = %s, nq3 = %s\n  find_atpert = 4\n  conv_thr_chi = 1.0d-6\n  iverbosity = 2\n/\n" $OD $q > hp_$tg.in
    t0=$(date +%s); $MPI hp.x -nk $NK -in hp_$tg.in > hp_$tg.out 2>&1; echo "$D/hp_$tg $(( $(date +%s)-t0 )) s" >> $R/timing_s1.log
    cp hp.Hubbard_parameters.dat Hubbard_parameters_$tg.dat 2>/dev/null; done
  local ok=1; for qq in "$@"; do done_ hp_${qq%%:*}.out || ok=0; done
  [ $ok = 1 ] && for d in tmp_*; do wclean $d; done; cd $R; }
case $PART in
  soc) cd S1/SOC; soc_one u447_afm 1; soc_one u447_fm 1; soc_one nc_afm 0; soc_one nc_fm 0 ;;
  k12) cd S1/SOC; soc_one k12_afm 1; soc_one k12_fm 1 ;;
  nsy) cd S1/SOC; soc_one nsy_afm 1; soc_one nsy_fm 1 ;;
  hp)  hpstate HP/U4.47 PP "q1:2 2 1" "qz:2 2 2"; hpstate S1/HPA a1g "q1:2 2 1"; hpstate S1/HPF PP "q1:2 2 1" ;;
  str) cd S1/STR; for n in lt_afm lt_fm jP_afm jP_fm jA_afm jA_fm; do pw $n; conv $n.out && wclean tmp_$n; done
       pw rlx_afm; if conv rlx_afm.out; then wclean tmp_rlx_afm; (cd $R && $X relaxed > /dev/null) && for n in r_afm r_fm; do pw $n; conv $n.out && wclean tmp_$n; done; fi ;;
  *) echo "PART = soc | k12 | nsy | hp | str"; exit 1 ;;
esac
cd $R; $X sum > /dev/null 2>&1; echo "### S1 $PART TAMAM $(date)"
