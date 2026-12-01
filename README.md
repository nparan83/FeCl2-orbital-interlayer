# FeCl2-orbital-interlayer

Data and code for

> N. Paran, *FeCl₂ as a test of linear-response DFT+U: the ⁵⁷Fe quadrupole splitting and the interlayer spin-flip energy*, to be submitted to Journal of Physics: Condensed Matter.

Every number in the tables and figures of the article can be traced to a file in this repository. The DFT calculations were run with Quantum ESPRESSO 7.2 (pw.x, hp.x, projwfc.x) and QE-GIPAW 7.2 on the TRUBA cluster (TÜBİTAK ULAKBİM). The analysis and figure scripts need Python 3 with NumPy and Matplotlib.

## Layout

| Folder | Contents |
|---|---|
| `calc/` | One compressed archive per calculation directory, with every Quantum ESPRESSO input (`*.in`) and output (`*.out`) and the small text files written next to them. Wavefunctions, `.save` directories (charge densities) and scratch directories are not included. Extract with `for f in calc/*.tar.gz; do tar xzf "$f"; done`. |
| `scripts/` | Input generation, orbital control and classification, linear-response U, EFG (GIPAW), spin–orbit diagnostics, dipolar lattice sum, and the SLURM job scripts. |
| `data/` | Run summaries written by the scripts on the cluster and the small derived data used in the article. |
| `figures/` | Script for Figs. 1–2 (`fecl2_figs_colab.py`) and its output (`figures/output/`, including `fig_data.txt`, every plotted number). |
| `MANIFEST.txt` | MD5 checksums of all files. |

Pseudopotentials are not included: `Fe.pbe-spn-kjpaw_psl.0.2.1.UPF`, `Cl.pbe-n-kjpaw_psl.0.3.0.UPF` and their fully relativistic counterparts (`Fe.rel-pbe-spn-kjpaw_psl.0.2.1`, `Cl.rel-pbe-n-kjpaw_psl.0.3.0`) are from PSlibrary (`scripts/fecl2_setup.sh` generates them with ld1.x from the PSlibrary inputs). The GIPAW-reconstruction versions are regenerated from the ld1.x inputs in `calc/efg.tar.gz` (`efg/pseudo_gipaw/*_gipaw.in`).

## Calculation directories (`calc/`)

| Archive | Article | Contents |
|---|---|---|
| `S0` | Sections 2, 3.1, 4 | U = 4 eV, symmetric cell: relaxation of the Cl coordinate with and without D3 (`relax_d3`, `relax_nod3`), cut-off and k-mesh convergence (`cv_*`), experimental z (`zexp_*`), minority-orbital scan from the five seeds (`orb0`–`orb5`; `orb0` = fractional solution, `orb1` = a₁g), supercell checks (`chk*`), C₃-breaking cells, and the spin–orbit runs (`soc_*`). Summary `data/S0_ozet.txt`. |
| `U3.0`, `U4.0`, `U5.0`, `U6.0` | Table 2 (a₁g column), Section 3.2 | Symmetric a₁g FM/AFM pairs (`c111_uu`, `c111_ud`) and other configurations of the first production round; summary `data/FeCl2_ozet_v1.txt`. The SOC configuration runs (`soc_c11*`) and the 1×1×2 cells are not used in the article (see the note below). |
| `U4.47` | Table 2, Table 3 | Symmetric a₁g FM/AFM pair at U_LR. |
| `EG` | Sections 3.1–3.3, Tables 1–3, Fig. 1 | Symmetry-free two-species cells with per-Fe orbital seeds (`o11` … `o33`, `r` = slower mixing) at U = 3, 4, 4.47, 5, 6 eV, and the 90 Ry (`e90_*`) and 12×12×2 (`k12_*`) checks at U = 4 eV. Summaries `data/fecl2_eg_ozet.txt` (U = 3–6 eV) and `data/fecl2_hp_ozet.txt` (all runs including U_LR). |
| `HP` | Section 3.3 | Linear-response U (hp.x, ortho-atomic projectors) from U_in = 4.50 eV: seed runs, fixed-occupation SCF, hp.x on 2×2×1 (`hp_q1`) and 3×3×1 (`hp_q2`) q meshes. Summary `data/hp_scf.dat`, `data/u_lr.txt`. |
| `efg` | Section 3.4, Table 4, Fig. 2 | GIPAW reruns and gipaw.x EFG calculations for a₁g, P–P, P–Q and Q–Q at U = 3, 4, 4.47, 5, 6 eV; ld1.x regeneration of the PAW datasets with GIPAW reconstruction. Summary `data/efg_sum.txt`. |
| `SOC2` | Section 4 (spin–orbit coupling) | Noncollinear PBE+U+SOC FM and AFM runs at U = 4 eV (spins along c), projwfc.x j, m_j-resolved projections, orbital moments (`lz_*.txt`) and Kohn–Sham gap (`gap_soc.txt`). |
| `S1` | Sections 3.3, 3.6, 4; Table 5 | Stage 1 controls: hp.x at U_in = 4.47 eV in the P–P AFM (2×2×1 and 2×2×2 q), a₁g AFM and P–P FM states (`S1/HPF`, `S1/HPA`, `HP/U4.47`); Liechtenstein U = 5.37, J = 0.9 eV (`S1/STR/jP_*`, `jA_*`); Cl relaxation in the P–P AFM state (`rlx_afm`) and FM at the relaxed positions (`r_fm`); spin–orbit runs at U = 4 (12×12×2, nosym) and U_LR with orbital moments and gaps (`S1/SOC`). Summary `data/s1_ozet.txt`. |
| `S2` | Section 3.6, Table 5, Fig. 1 | Self-consistent DFT+U+V (hp.x, U on Fe 3d, V to the six nearest Cl 3p): seeds, fixed-occupation SCF, hp.x (2×2×1; 2×2×2 check) per iteration (`S2/UV/it*`), Hubbard cards (`card_*.txt`, `HUBBARD_q*.dat`, `Hubbard_parameters_q*.dat`), and the E_flip runs at the converged card (`S2/FLIP`). Summary `data/s2_ozet.txt` (its `nonPP` label groups P–Q, Q–Q and mixed cells; the reclassified values are in `data/stage12_summary.txt`). |
| `S2DEC_LT` | Section 3.6, Table 5, Fig. 1 | Decomposition of the DFT+U+V result (`S2/DEC`: control card U = 4.47 eV / V = 0, U = 3.818 eV / V = 0, U = 4.47 eV / V = −0.143 eV) and the 4.2 K lattice runs with additional FM seeds (`S1/STR/lt_*`). Summary `data/s2_dec_ozet.txt`. |
| `top_level` | — | Job scripts and SLURM logs run in the top directory, run summaries, job-ID lists. |

## Where each result comes from

| Article item | Data file(s) | Produced by |
|---|---|---|
| Production settings (Section 2): cut-offs, k mesh, z = 0.25432 (0.25460 without D3) | `data/settings.txt`, `data/S0_ozet.txt`, `data/FeCl2_ozet_v1.txt` | `scripts/fecl2_s0.sh`, `scripts/fecl2_decide.py` |
| Convergence of E_flip (cut-off, k mesh, z) | `data/FeCl2_ozet_v1.txt`, `data/test_ozet.txt`, `data/fecl2_hp_ozet.txt` (`e90_*`, `k12_*`) | `scripts/fecl2_test.sh`, `scripts/fecl2_eg.py` |
| Fractional solution: +753 meV/Fe above a₁g, −TS (Section 3.1) | `data/S0_ozet.txt` (`orb0` vs `orb1`) | `scripts/fecl2_s0.sh` |
| Orbital classes P and Q, their vectors, Table 1 | `data/fecl2_hp_ozet.txt` (vectors and energies of every run) | `scripts/fecl2_eg.py`; classes re-derived in `figures/fecl2_figs_colab.py` |
| E_flip by class, Table 2, Fig. 1 (lines) | `data/fecl2_hp_ozet.txt`; a₁g at U = 3–6 eV from `data/FeCl2_ozet_v1.txt` | `figures/fecl2_figs_colab.py` → `figures/output/fig_data.txt` |
| U_LR = 4.47 eV (Section 3.3): first step, 3×3×1 check | `data/hp_scf.dat`, `data/u_lr.txt` | `scripts/fecl2_hp.py`, `scripts/fecl2_hp.sh` |
| U_LR second step and state/order/q dependence (4.4722, 4.4721, 4.4575, 4.4692 eV) | `data/s1_ozet.txt`, `data/stage12_summary.txt` | `scripts/fecl2_s1.py`, `scripts/fecl2_s1.sh` (`PART=hp`) |
| EFG, ΔE_Q, η, principal-axis tilt, C₃ averages, Table 3, Fig. 2 | `data/efg_sum.txt` | `scripts/fecl2_efg.py`, `scripts/fecl2_efg.sh`; ΔE_Q and C₃ averages in `figures/fecl2_figs_colab.py` |
| Occupation-matrix calibration of V_cc (Eq. 5: a = −1.041, b = 0.043, rms 0.005 a.u.) and the spin–orbit estimate ΔE_Q = +1.02 … +1.03 mm/s | `calc/efg.tar.gz`, `data/efg_occ_calib_out.txt` (36 points), `data/s1_ozet.txt` (X and dEQ(est) of each spin–orbit run) | `scripts/efg_occ_calib.py`; `scripts/fecl2_s1.py` |
| Dipolar energy: lattice sum −0.096 (−0.098 on the 4.2 K lattice) meV/Fe, Lorentz term; continuum Eq. (6) −0.0965 meV/Fe and 4πM = 7.75 kOe; exchange part 0.360 meV/Fe, Eq. (7) | `data/dipsum_out.txt`, `data/dipole_continuum.txt` | `scripts/dipsum.py a c 4.3 R`; `scripts/dipole_continuum.py 3.583 17.445 4.3` |
| Table 5 and the DFT+U+V paragraph (Section 3.6): Hund J, relaxed positions, 4.2 K lattice, DFT+U+V card and E_flip, decomposition, orbital energies | `data/stage12_summary.txt` (from `calc/S1`, `calc/S2`, `calc/S2DEC_LT`) | `scripts/stage12_sum.py`; runs by `scripts/fecl2_s1.sh`, `scripts/lt_seed.sh`, `scripts/fecl2_s2.py` + `fecl2_s2.sh`, `scripts/s2_dec.py` + `s2_dec.sh` |
| Spin–orbit single-ion properties: L_z = +0.59, moments, gap 2.9 eV (Section 4) | `data/soc_tani.txt`, `data/lz_soc_afm_z.txt`, `data/lz_soc_fm_z.txt`, `data/gap_soc.txt`, `data/s1_ozet.txt` | `scripts/fecl2_soc2.sh`, `scripts/fecl2_lz.py`, `scripts/soc_gap.py` |

**Class labels in the cluster summaries.** `fecl2_eg_ozet.txt` and `fecl2_hp_ozet.txt` were written with a family-overlap threshold of 0.97, which labels the Q family `other` because Q carries 4.7–6.9 % d_z² admixture (its overlap with its z²-free reference is 0.965–0.976). The article uses the classification stated in Section 2 (a₁g if the z² weight exceeds 0.8 on both Fe; otherwise the family with the larger overlap with a D₃d image of P or Q, threshold 0.95), applied to the printed vectors by `figures/fecl2_figs_colab.py`, which also checks the result against Table 2. `scripts/fecl2_efg.py` uses the same rule (`kind2`).

**Not used in the article.** The first production round (`calc/U3.0` … `U6.0`) also contains SOC configuration runs and 1×1×2 cells for an exchange-constant fit that did not converge to consistent spin–orbit states; only the symmetric collinear a₁g pairs from these directories enter the article. No spin–orbit interlayer energy is reported: total-energy differences between the noncollinear runs (`calc/S0`, `calc/SOC2`, `calc/S1/S1/SOC`) depend on the symmetry setting and k mesh for the same local state; these runs are used only for single-ion properties. The experimental values (M_s, H_c, quadrupole splitting, lattice) are entered by hand in `figures/fecl2_figs_colab.py` and `scripts/dipsum.py` with their references.

## Reproducing

```bash
python3 figures/fecl2_figs_colab.py      # prints the class table, checks it against Table 2, writes figures/output/
python3 scripts/stage12_sum.py           # Table 5 and Section 3.6 from calc/S1, S2, S2DEC_LT -> data/stage12_summary.txt
python3 scripts/dipole_continuum.py 3.583 17.445 4.3
for R in 100 200 300; do python3 scripts/dipsum.py 3.603 17.536 4.3 $R; done
for f in calc/*.tar.gz; do tar xzf "$f"; done
python3 scripts/soc_gap.py SOC2/soc_afm_z.out SOC2/soc_fm_z.out
```

The same figure script runs unchanged in Google Colab (it then reads the result archives from Google Drive).

## How to cite

Data set (Zenodo): DOI to be added at release.

## License

MIT (see `LICENSE`).
