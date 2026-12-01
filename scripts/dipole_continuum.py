# dipole_continuum.py - continuum interlayer dipolar energy, Eq. (6): dE_dip = E_dip(FM) - E_dip(AFM) = -(1/2) mu 4 pi M,
# M = mu / v_Fe (cgs), v_Fe = (sqrt(3)/2) a^2 c / 3 for the hexagonal CdCl2-type cell (3 Fe per cell).
# Usage: python3 scripts/dipole_continuum.py a c mu   (A, A, muB)  e.g. 3.583 17.445 4.3 (4.2 K lattice, Birgeneau 1972)
import sys, math
a, c, mu = (float(x) for x in sys.argv[1:4])
MUB, MEV = 9.2740100783e-21, 1.602176634e-15            # erg/G, erg per meV
v = math.sqrt(3) / 2 * a * a * c / 3 * 1e-24              # cm^3 per Fe
M = mu * MUB / v                                          # emu/cm^3
dE = -0.5 * mu * MUB * 4 * math.pi * M / MEV
print('a=%.3f c=%.3f mu=%.2f muB: v_Fe=%.3f A^3, 4piM=%.3f kOe, dE_dip=%.4f meV/Fe, E_ex=0.264-dE=%.4f meV/Fe'
      % (a, c, mu, v * 1e24, 4 * math.pi * M / 1e3, dE, 0.264 - dE))
