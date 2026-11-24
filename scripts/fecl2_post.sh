#!/bin/bash
#SBATCH -J fecl2_post
#SBATCH -p hamsi
#SBATCH -A nparan
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=00:20:00
#SBATCH --output=fecl2_post_%j.out
# After S0 + inter + test: one summary file and a small archive (no .out files).
cd ${SLURM_SUBMIT_DIR:-.}
{ echo "== S0"; cat S0_ozet.txt; echo "== inter"; python3 fecl2_decide.py inter; echo "== test"; cat test_ozet.txt
  echo "== timing (name s nat niter)"; cat S0/timing.log U*/timing.log 2>/dev/null; } > FeCl2_ozet_v1.txt 2>&1
tar czf FeCl2_sonuc_v1.tar.gz settings.txt fft_base.txt FeCl2_ozet_v1.txt U*/configs.dat 2>/dev/null
cat FeCl2_ozet_v1.txt | head -80; echo "### POST TAMAM $(date)"
