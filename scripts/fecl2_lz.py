# fecl2_lz.py - orbital moment sign per Fe from projwfc j,m_j-resolved PDOS (noncollinear + SOC, moments || c).
# n(j,m_j) = integral of pdos column up to E_F (from the scf output); J_z = sum m_j n(j,m_j) over d_j1.5 and d_j2.5;
# S_z = (Tr ns_up - Tr ns_down)/2 from the last HUBBARD OCCUPATIONS block of the scf output; L_z = J_z - S_z.
# Hund (d6, more than half filled): L parallel S -> L_z*S_z > 0.  Usage: python3 fecl2_lz.py <scf.out> <filpdos prefix>
# ASCII only. numpy only.
import sys, re, glob
import numpy as np
out, pre = sys.argv[1], sys.argv[2]
t = open(out).read()
ef = float(re.findall(r"the Fermi energy is\s+(-?[\d.]+)\s+ev", t)[-1])
E = re.findall(r"^!\s+total energy\s+=\s+(-?[\d.]+)\s+Ry", t, re.M)
blk = t[t.rfind("HUBBARD OCCUPATIONS"):]
tr = [(float(a), float(b)) for a, b in re.findall(r"Tr\[ns\(\s*\d+\)\] \(up, down, total\) =\s+(\S+)\s+(\S+)", blk)]
print("# %s  E = %s Ry  E_F = %.4f eV" % (out, E[-1] if E else "-", ef))
print("# atom  S_z(ns)   J_z(d)   L_z = J_z - S_z   L_z*S_z   n_d(pdos)   n(m_j) j=5/2: -5/2..5/2 | j=3/2: -3/2..3/2")
ia = 0
for at in sorted(set(int(re.search(r"atm#(\d+)", f).group(1)) for f in glob.glob(pre + ".pdos_atm#*_wfc#*(d_j*"))):
    nm = {}
    for j in ("2.5", "1.5"):
        f = glob.glob("%s.pdos_atm#%d(*)_wfc#*(d_j%s)" % (pre, at, j))
        d = np.loadtxt(f[-1]); e = d[:, 0]; de = e[1] - e[0]; m = e <= ef
        nm[j] = d[m, 2:].sum(axis=0) * de
    jz = sum((np.arange(len(v)) - (len(v) - 1) / 2.0) @ v for v in nm.values())
    sz = 0.5 * (tr[ia][0] - tr[ia][1]); lz = jz - sz; ia += 1
    print("Fe%-3d %8.3f %8.3f %12.3f %12.3f %10.3f   %s | %s" % (at, sz, jz, lz, lz * sz, sum(v.sum() for v in nm.values()),
          " ".join("%.3f" % x for x in nm["2.5"]), " ".join("%.3f" % x for x in nm["1.5"])))
