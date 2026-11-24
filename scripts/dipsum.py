# Lattice dipole sums for FeCl2 (CdCl2 type, R-3m), moments along c.
# Field at an Fe site (z component, along its own moment) from all other Fe within a sphere of radius R.
# Gaussian units: mu_B/A^3 = 9274.01 G.  Usage: python3 dipsum.py a c mu R
import sys, numpy as np
a, c, mu, R = (float(x) for x in sys.argv[1:5])
G = 9274.0100783 * mu                       # G per (1/A^3) for a moment mu (mu_B)
a1 = np.array([a, 0, 0]); a2 = np.array([-a/2, a*np.sqrt(3)/2, 0])
basis = [(0, 0, 0), (2/3, 1/3, 1/3), (1/3, 2/3, 2/3)]   # hexagonal setting, 3 layers per c
n = int(R / a) + 2; m = int(R / c) + 2
I, J = np.meshgrid(np.arange(-n, n + 1), np.arange(-n, n + 1), indexing='ij')
inplane = I.ravel()[:, None] * a1 + J.ravel()[:, None] * a2
sums = {'FM': 0.0, 'AFM': 0.0}
for k in range(-m, m + 1):
    for b, (fx, fy, fz) in enumerate(basis):
        layer = 3 * k + b                         # layer index along c
        shift = fx * a1 + fy * a2 + np.array([0, 0, (k + fz) * c])
        r = inplane + shift
        d = np.linalg.norm(r, axis=1)
        sel = (d > 1e-6) & (d <= R)
        cos2 = (r[sel, 2] / d[sel]) ** 2
        t = ((3 * cos2 - 1) / d[sel] ** 3).sum()
        sums['FM'] += t
        sums['AFM'] += t * (1 if layer % 2 == 0 else -1)
V = a * a * np.sqrt(3) / 2 * c / 3                # volume per Fe (A^3)
lor = 4 * np.pi / 3 / V                            # Lorentz term (4 pi M / 3) in 1/A^3 units
hf, ha = sums['FM'] * G, sums['AFM'] * G
print("R=%.0f A  H_near(FM)=%.1f G  H_AFM=%.1f G  Lorentz=%.1f G  H_FM+Lorentz=%.1f G" % (R, hf, ha, lor * G, hf + lor * G))
muBT = 0.0578838                                    # meV/T per mu_B
dE = -0.5 * mu * muBT * ((hf + lor * G) - ha) * 1e-4   # E_FM - E_AFM (dipolar, intrinsic), meV per Fe
print("dE_dip(FM-AFM) = %.4f meV/Fe   [sphere only, no Lorentz: %.4f]" % (dE, -0.5 * mu * muBT * (hf - ha) * 1e-4))
