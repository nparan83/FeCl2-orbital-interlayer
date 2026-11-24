# FeCl2-orbital-interlayer

Data and code for

> N. Paran, *Orbital ground state and interlayer coupling of FeCl₂ in linear-response DFT+U: the ⁵⁷Fe quadrupole splitting versus the spin-flip field*, to be submitted to Journal of Physics: Condensed Matter.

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
| `top_level` | — | Job scripts and SLURM logs run in the top directory, run summaries, job-ID lists. |

## Where each result comes from

| Article item | Data file(s) | Produced by |
|---|---|---|
| Production settings (Section 2): cut-offs, k mesh, z = 0.25432 (0.25460 without D3) | `data/settings.txt`, `data/S0_ozet.txt`, `data/FeCl2_ozet_v1.txt` | `scripts/fecl2_s0.sh`, `scripts/fecl2_decide.py` |
| Convergence of E_flip (cut-off, k mesh, z) | `data/FeCl2_ozet_v1.txt`, `data/test_ozet.txt`, `data/fecl2_hp_ozet.txt` (`e90_*`, `k12_*`) | `scripts/fecl2_test.sh`, `scripts/fecl2_eg.py` |
| Fractional solution: +753 meV/Fe above a₁g, −TS (Section 3.1) | `data/S0_ozet.txt` (`orb0` vs `orb1`) | `scripts/fecl2_s0.sh` |
| Orbital classes P and Q, their vectors, Table 1 | `data/fecl2_hp_ozet.txt` (vectors and energies of every run) | `scripts/fecl2_eg.py`; classes re-derived in `figures/fecl2_figs_colab.py` |
| E_flip by class, Table 2, Fig. 1 | `data/fecl2_hp_ozet.txt`; a₁g at U = 3–6 eV from `data/FeCl2_ozet_v1.txt` | `figures/fecl2_figs_colab.py` → `figures/output/fig_data.txt` |
| U_LR = 4.47 eV (4.4819 eV on 3×3×1) | `data/hp_scf.dat`, `data/u_lr.txt` | `scripts/fecl2_hp.py`, `scripts/fecl2_hp.sh` |
| Dipolar energy −0.096 meV/Fe, Lorentz term, field difference (Section 4, Eq. 5) | `data/dipsum_out.txt` | `scripts/dipsum.py 3.603 17.536 4.3 R` (R = 100, 200, 300 Å) |
| EFG, ΔE_Q, η, principal-axis tilt, C₃ averages, Table 4, Fig. 2 | `data/efg_sum.txt` | `scripts/fecl2_efg.py`, `scripts/fecl2_efg.sh`; ΔE_Q and C₃ averages in `figures/fecl2_figs_colab.py` |
| SOC: E_flip = 6.06 meV/Fe, L_z = +0.59, moments, gap 2.9 eV (Section 4) | `data/soc_tani.txt`, `data/lz_soc_afm_z.txt`, `data/lz_soc_fm_z.txt`, `data/gap_soc.txt` | `scripts/fecl2_soc2.sh`, `scripts/fecl2_lz.py`, `scripts/soc_gap.py` |

**Class labels in the cluster summaries.** `fecl2_eg_ozet.txt` and `fecl2_hp_ozet.txt` were written with a family-overlap threshold of 0.97, which labels the Q family `other` because Q carries 4.7–6.9 % d_z² admixture (its overlap with its z²-free reference is 0.965–0.976). The article uses the classification stated in Section 2 (a₁g if the z² weight exceeds 0.8 on both Fe; otherwise the family with the larger overlap with a D₃d image of P or Q, threshold 0.95), applied to the printed vectors by `figures/fecl2_figs_colab.py`, which also checks the result against Table 2. `scripts/fecl2_efg.py` uses the same rule (`kind2`).

**Not used in the article.** The first production round (`calc/U3.0` … `U6.0`) also contains SOC configuration runs and 1×1×2 cells for an exchange-constant fit that did not converge to consistent spin–orbit states; only the symmetric collinear a₁g pairs from these directories enter the article. The experimental values (M_s, H_c, quadrupole splitting, lattice) are entered by hand in `figures/fecl2_figs_colab.py` and `scripts/dipsum.py` with their references.

## Reproducing

```bash
python3 figures/fecl2_figs_colab.py      # prints the class table, checks it against Table 2, writes figures/output/
for R in 100 200 300; do python3 scripts/dipsum.py 3.603 17.536 4.3 $R; done
for f in calc/*.tar.gz; do tar xzf "$f"; done
python3 scripts/soc_gap.py SOC2/soc_afm_z.out SOC2/soc_fm_z.out
```

The same figure script runs unchanged in Google Colab (it then reads the result archives from Google Drive).

## How to cite

Data set (Zenodo): DOI to be added at release.

## License

MIT (see `LICENSE`).
