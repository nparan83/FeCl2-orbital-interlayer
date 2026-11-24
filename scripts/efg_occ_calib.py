# efg_occ_calib.py - calibrate the GIPAW V_cc of the collinear solutions against the on-site quadrupole of the Fe 3d
# occupation matrix, X = sum_sigma sum_m n_mm q_m (q = 2,1,1,-2,-2 for z2,xz,yz,x2-y2,xy), and apply it to the SOC state.
# Run after extracting calc/efg.tar.gz in the repository root:  python3 scripts/efg_occ_calib.py
import re, glob, numpy as np
q = np.array([2., 1., 1., -2., -2.])            # <3cos^2-1> weights in QE real-harmonic order z2,xz,yz,x2-y2,xy
def occ(fn):
    t = open(fn).read(); blk = t.split('HUBBARD OCCUPATIONS')[-1]
    out = {}
    for at, body in re.findall(r'ATOM\s+(\d+) -+\n(.*?)(?=ATOM|\Z)', blk, re.S):
        mats = re.findall(r'occupation matrix ns \(before diag\.\):\n((?:\s+-?\d\.\d+.*\n){5})', body)
        if len(mats) == 2:
            X = sum(np.diag(np.array([[float(x) for x in r.split()] for r in m.strip().split('\n')])) @ q for m in mats)
            out[int(at)] = X
    return out
# GIPAW V_cc per Fe from efg_sum
V = {}; U = None
for l in open('efg/efg_sum.txt'):
    m = re.match(r'== U (\S+)', l)
    if m: U = m.group(1); cls = None; continue
    w = l.split()
    if len(w) > 10 and w[0] in ('PP-F', 'PQ-a', 'QQ-F', 'a1g'): cls = w[0]
    if U and cls and 'Fe1' in w or (U and cls and 'Fe2' in w):
        fe = 'Fe1' if 'Fe1' in w else 'Fe2'
        V[(U, cls, fe)] = float(w[-2])
fmap = {'PP-F': 'PPF', 'PQ-a': 'PQa', 'QQ-F': 'QQF', 'a1g': 'a1g'}
xs, ys, lab = [], [], []
for (U, cls, fe), v in sorted(V.items()):
    fn = 'efg/U%s/%s.out' % (U, fmap[cls])
    o = occ(fn); at = min(o) if fe == 'Fe1' else max(o)
    xs.append(o[at]); ys.append(v); lab.append('%s %s %s' % (U, cls, fe))
xs, ys = np.array(xs), np.array(ys)
A, B = np.polyfit(xs, ys, 1); res = ys - (A * xs + B)
for l, x, y, r in zip(lab, xs, ys, res): print('%-18s X=%+.4f Vcc=%+.4f res=%+.4f' % (l, x, y, r))
print('fit: Vcc = %.4f * X + %.4f   rms %.4f a.u.  max %.4f' % (A, B, np.sqrt(np.mean(res**2)), abs(res).max()))
# SOC state: diagonal of the two spin blocks from soc_tani (|n| = n on the diagonal)
