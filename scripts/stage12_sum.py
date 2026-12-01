# stage12_sum.py - every number of Table 5 (section 3.6) and of the DFT+U+V paragraph, recomputed from the outputs in
# calc/S1.tar.gz, calc/S2.tar.gz and calc/S2DEC_LT.tar.gz.  Run from the repository root:
#   python3 scripts/stage12_sum.py            -> data/stage12_summary.txt
# Classification as in the manuscript (Sec. 2): a1g if both Fe have z2 weight > 0.8, otherwise family P or Q by the larger
# overlap with any D3d image of the reference orbitals in data/fecl2_hp_ozet.txt (threshold 0.95).
import os, re, sys, glob, math, tarfile
import numpy as np
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(R, 'scripts'))
import fecl2_eg as e
RY = 13605.693122994; EX = 0.360; REF = 0.7461
W = '/tmp/fecl2_stage12'; os.makedirs(W, exist_ok=True)
for a in ('S1', 'S2', 'S2DEC_LT'):
    with tarfile.open(os.path.join(R, 'calc', a + '.tar.gz')) as t:
        t.extractall(os.path.join(W, a), **({'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}))
txt = open(os.path.join(R, 'data', 'fecl2_hp_ozet.txt')).read()
P = np.array(re.search(r'reference orbital P from \S+\s*:\s*(.*)', txt).group(1).split()[:5], float)
Q = np.array(re.search(r'partner orbital\s+Q\s*:\s*(.*)', txt).group(1).split()[:5], float)
IMG = []
for k in range(3):
    p = 2 * math.pi * k / 3; G = np.eye(5)
    for i, q in ((1, p), (3, 2 * p)): G[i:i+2, i:i+2] = [[math.cos(q), math.sin(q)], [-math.sin(q), math.cos(q)]]
    IMG += [G, np.diag([1.0, -1.0, 1.0, 1.0, -1.0]) @ G]
def fam(v):
    v = np.asarray(v) / np.linalg.norm(v)
    ov = {f: max(abs(float(v @ (G @ r))) for G in IMG) / np.linalg.norm(r) for f, r in (('P', P), ('Q', Q))}
    f = max(ov, key=ov.get); return f if ov[f] >= 0.95 else 'x'
def cls(r):
    a = r['atoms']
    if min(x['v'][0] ** 2 for x in a) > 0.8: return 'a1g'
    return ''.join(sorted('A' if x['v'][0] ** 2 > 0.8 else fam(x['v']) for x in a))
def run(f):
    r = e.parse(f); assert r['ok'], f; return cls(r), r['E']
def lastE(f): return float(re.findall(r'^!\s+total energy\s+=\s+(-?[\d.]+)', open(f).read(), re.M)[-1])
def flip(fm, afm): return (fm - afm) / 2 * RY
L = ['# FeCl2 stage 1-2 controls (Table 5 and section 3.6), E_flip = [E(FM) - E(AFM)]/2 per Fe, meV/Fe; ratio vs 0.360',
     '# source archives: calc/S1.tar.gz, calc/S2.tar.gz, calc/S2DEC_LT.tar.gz; reference P-P at U_LR (v1d) %.4f' % REF]
def row(name, val, src):
    L.append('%-46s %8.4f  %+6.1f%%  ratio %.2f   [%s]' % (name, val, 100 * (val / REF - 1), val / EX, src))
S1 = os.path.join(W, 'S1'); S2 = os.path.join(W, 'S2'); SD = os.path.join(W, 'S2DEC_LT')
# linear-response U (stage 1)
for l in open(os.path.join(S1, 's1_ozet.txt')):
    if re.match(r'(P-P|a1g) (AFM|FM)\s+q', l): L.append('U_LR check: ' + l.strip())
# Hund J (Liechtenstein U 5.37, J 0.9)
for k, tag in (('P-P', 'jP'), ('a1g', 'jA')):
    ca, ea = run(os.path.join(S1, 'S1/STR/%s_afm.out' % tag)); cf, ef = run(os.path.join(S1, 'S1/STR/%s_fm.out' % tag))
    assert ca == cf, (tag, ca, cf); L.append('Hund J (U 5.37, J 0.9), %-4s E_flip %.4f  [S1/STR/%s_{afm,fm}.out, class %s]' % (k, flip(ef, ea), tag, ca))
    if k == 'P-P': row('Hund J (U 5.37, J 0.9) P-P', flip(ef, ea), 'S1/STR/%s_*.out' % tag)
# relaxed positions: AFM energy = last BFGS step (P-P), FM scf at the relaxed positions (r_afm scf fell into Q-Q)
cf, ef = run(os.path.join(S1, 'S1/STR/r_fm.out')); assert cf == 'PP', cf
row('Cl positions relaxed (AFM, fixed cell) P-P', flip(ef, lastE(os.path.join(S1, 'S1/STR/rlx_afm.out'))), 'rlx_afm last step / r_fm')
# 4.2 K lattice
R4 = {}
for f in sorted(glob.glob(os.path.join(SD, 'S1/STR/lt_*.out'))):
    c, E = run(f); m = 'afm' if 'afm' in f else 'fm'; R4.setdefault((c, m), []).append(E)
    L.append('   4.2K %-14s %-4s %.8f' % (os.path.basename(f)[:-4], c, E))
row('4.2 K lattice P-P', flip(min(R4[('PP', 'fm')]), min(R4[('PP', 'afm')])), 'S1/STR/lt_*.out')
# self-consistent DFT+U+V
card = open(os.path.join(S2, 'S2/UV/card_final.txt')).read().split('\n')
L.append('U+V final card: ' + ' | '.join(l for l in card[1:3]))
L.append('q-check: ' + ' '.join(open(os.path.join(S2, 'S2/UV/hp_q2_check.txt')).read().split()[-5:]))
RV = {}
for f in sorted(glob.glob(os.path.join(S2, 'S2/FLIP/uv_*.out'))):
    c, E = run(f); RV.setdefault((c, os.path.basename(f).split('_')[1]), []).append(E)
for c in ('PP', 'PQ', 'QQ', 'a1g', 'AP'):
    if (c, 'afm') in RV and (c, 'fm') in RV:
        v = flip(min(RV[(c, 'fm')]), min(RV[(c, 'afm')])); L.append('DFT+U+V E_flip %-4s %.4f' % (c, v))
        if c == 'PP': row('self-consistent DFT+U+V P-P', v, 'S2/FLIP/uv_*.out')
for c in ('P', 'Q'):
    pass
eA = {c: min(RV[(c, 'afm')]) for c in ('PP', 'QQ', 'a1g', 'AP') if (c, 'afm') in RV}
L.append('DFT+U+V orbital energies (AFM): E(P)-E(a1g) %.2f, E(Q)-E(P) %.2f meV/Fe' % ((eA['PP'] - eA['a1g']) / 2 * RY, (eA['QQ'] - eA['PP']) / 2 * RY))
# decomposition
RD = {}
for f in sorted(glob.glob(os.path.join(SD, 'S2/DEC/d_*.out'))):
    tag, m = os.path.basename(f)[:-4].split('_')[1:3]; c, E = run(f); RD.setdefault((tag, c, m), []).append(E)
for tag, name in (('c0', 'control U 4.47, V 1e-8'), ('uUVv0', 'U 3.818, V 0'), ('u447vUV', 'U 4.47, V -0.143')):
    for c in ('PP', 'QQ', 'a1g'):
        if (tag, c, 'afm') in RD and (tag, c, 'fm') in RD:
            v = flip(min(RD[(tag, c, 'fm')]), min(RD[(tag, c, 'afm')])); L.append('decomposition %-24s %-4s %.4f' % (name, c, v))
            if c == 'PP' and tag != 'c0': row('  ' + name + ' P-P', v, 'S2/DEC/d_%s_*.out' % tag)
out = os.path.join(R, 'data', 'stage12_summary.txt'); open(out, 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
