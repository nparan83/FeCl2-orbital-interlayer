# FeCl2 figures for the J. Phys.: Condens. Matter manuscript - Colab, one cell.
# Reads from Drive (Research/DFT/FeCl2): FeCl2_v1d_sonuc.tar.gz (fecl2_hp_ozet.txt: all collinear runs U = 3-6 eV + U_LR)
#   and FeCl2_efg_sonuc_v11.tar.gz (efg/efg_sum.txt: GIPAW EFG per solution and U).
# Fig. 1 also marks the P-P stage 1-2 controls (4.2 K lattice, self-consistent DFT+U+V) from data/stage12_summary.txt
#   (read from the public GitHub repository when run in Colab).
# Writes to Research/DFT/FeCl2/figs: fig1_eflip.png/.pdf, fig2_efg.png/.pdf, fig_data.txt (every plotted number).
# Classes are re-derived from the printed minority-orbital vectors exactly as in the manuscript (Sec. 2): a1g if both Fe
#   have z2 weight > 0.8; otherwise the family (P or Q) with the larger overlap with any D3d image of the reference orbital,
#   threshold 0.95 (the Q partner carries ~6 % z2). E_flip = [E(FM) - E(AFM)]/2 from the lowest converged run of each
#   class and order. a1g E_flip from the symmetric runs (Eflip(a1g) column of the class table).
# Experiment: M_s H_c = 4.3 muB x 10.6 kOe = 0.264 meV/Fe [Jacobs & Lawrence 1967]; exchange part 0.264 + 0.096 = 0.360
#   meV/Fe (dipolar lattice sum, this work); Mossbauer dE_Q = +1.36(3) mm/s at 4.2 K [Ono et al. 1964].
import os, re, glob, math, tarfile
import numpy as np
import matplotlib.pyplot as plt
try:
    from google.colab import drive; drive.mount('/content/drive'); ROOT = '/content/drive/MyDrive'
except Exception:
    ROOT = os.environ.get('FECL2_ROOT', '.')
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) if '__file__' in globals() else ''
if REPO and os.path.exists(os.path.join(REPO, 'data', 'fecl2_hp_ozet.txt')):
    # repository mode: python3 figures/fecl2_figs_colab.py  (reads data/, writes figures/output/)
    W = os.path.join(REPO, 'data'); FD = os.path.join(REPO, 'figures', 'output'); os.makedirs(FD, exist_ok=True)
else:
    D = os.path.join(ROOT, 'Research/DFT/FeCl2'); W = '/tmp/fecl2_figs'; FD = os.path.join(D, 'figs')
    os.makedirs(W, exist_ok=True); os.makedirs(FD, exist_ok=True)
    for f in ('FeCl2_v1d_sonuc.tar.gz', 'FeCl2_efg_sonuc_v11.tar.gz'):
        p = os.path.join(D, f); assert os.path.exists(p), 'eksik: ' + p
        with tarfile.open(p) as t: t.extractall(W, **({'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}))
def find(n):
    f = sorted(glob.glob(os.path.join(W, '**', n), recursive=True), key=len); assert f, n + ' bulunamadi'; return f[0]
RY = 13605.693122994; MUB = 0.05788381806; MS = 4.3
EXP_FLIP, EXP_EX, EXP_EQ, EXP_EQ_ERR = MS * MUB * 1.06, 0.264 + 0.096, 1.36, 0.03
# ---------- interlayer energy ----------
txt = open(find('fecl2_hp_ozet.txt')).read()
P = np.array(re.search(r'reference orbital P from \S+\s*:\s*(.*)', txt).group(1).split()[:5], float)
Q = np.array(re.search(r'partner orbital\s+Q\s*:\s*(.*)', txt).group(1).split()[:5], float)
def images():
    out = []; M = np.diag([1.0, -1.0, 1.0, 1.0, -1.0])
    for k in range(3):
        p = 2 * math.pi * k / 3; R = np.eye(5)
        for i, q in ((1, p), (3, 2 * p)): R[i:i+2, i:i+2] = [[math.cos(q), math.sin(q)], [-math.sin(q), math.cos(q)]]
        out += [R, M @ R]
    return out
IMG = images()
def fam(v):
    v = v / np.linalg.norm(v)
    ov = {f: max(abs(float(v @ (G @ r))) for G in IMG) / np.linalg.norm(r) for f, r in (('P', P), ('Q', Q))}
    f = max(ov, key=ov.get); return f, ov[f]
def kind(v1, v2):
    if min(v1[0] ** 2 / (v1 @ v1), v2[0] ** 2 / (v2 @ v2)) > 0.8: return 'a1g'
    (f1, o1), (f2, o2) = fam(v1), fam(v2)
    if min(o1, o2) < 0.95: return 'other'
    return 'PP' if f1 + f2 == 'PP' else ('QQ' if f1 + f2 == 'QQ' else 'PQ')
runs = {}
for l in txt.splitlines():
    w = l.split()
    if len(w) >= 20 and re.match(r'eg_U[\d.]+_(afm|fm)_o\d+r?$', w[0]) and w[1] == 'yes':
        U = float(w[0].split('_')[1][1:]); mag = w[0].split('_')[2]
        v = np.array([float(x) for x in w[9:14] + w[15:20]]); k = kind(v[:5], v[5:])
        if k in ('PP', 'QQ', 'PQ'):
            key = (U, k, mag)
            if key not in runs or float(w[3]) < runs[key][0]: runs[key] = (float(w[3]), w[0])
A1G = {float(u): float(e) for u, e in re.findall(r'^eg\s+([\d.]+)\s+\S+\s+[\d.-]+\s+([\d.]+)\s', txt, re.M)}
FLIP = {}
for (U, k, mag), (E, n) in runs.items():
    if mag == 'afm' and (U, k, 'fm') in runs: FLIP[(U, k)] = (runs[(U, k, 'fm')][0] - E) / 2 * RY
for U, e in A1G.items(): FLIP[(U, 'a1g')] = e
ULR = 4.47
# stage 1-2 controls for the P-P class (Table 5): data/stage12_summary.txt (scripts/stage12_sum.py)
try:
    st = open(find('stage12_summary.txt')).read()
except AssertionError:
    import urllib.request
    st = urllib.request.urlopen('https://raw.githubusercontent.com/nparan83/FeCl2-orbital-interlayer/main/data/stage12_summary.txt').read().decode()
def stval(name): return float(re.search(r'^' + re.escape(name) + r'\s+([\d.]+)', st, re.M).group(1))
E42 = stval('4.2 K lattice P-P'); EUV = stval('self-consistent DFT+U+V P-P')
UUV = float(re.search(r'Fe1-3d Fe1-3d 1 1 ([\d.]+)', st).group(1))
Us = sorted({u for u, k in FLIP})
# ---------- EFG ----------
efg, cur = {}, None
for l in open(find('efg_sum.txt')):
    m = re.match(r'== U ([\d.]+)', l)
    if m: U = float(m.group(1)); continue
    m = re.match(r'\s+(a1g|PP-F|PQ-a|QQ-F)\s', l)
    if m: cur = m.group(1)
    m = re.search(r'(Fe\d)\s+([+-][\d.]+)\s+[+-][\d.]+\s+([\d.]+)\s+\(\s*\S+\s+\S+\s+\S+\)\s+([\d.]+)\s+([+-][\d.]+)\s+([+-][\d.]+)\s*$', l)
    if m and cur: efg.setdefault((U, cur), []).append(dict(fe=m.group(1), Vzz=float(m.group(2)), eta=float(m.group(3)),
                                                          ang=float(m.group(4)), Vcc=float(m.group(5)), dEQ=float(m.group(6))))
K = 37.594 / 2 / 11.6248                    # mm/s per Ha/bohr^2 (eQV/2h, Q = 0.16 b; 1 mm/s = 11.6248 MHz)
def vcc(U, f):   # f = 'P' or 'Q'; Q from QQ-F, else from the Q layer of PQ-a (locality check in the manuscript)
    if f == 'P': return efg[(U, 'PP-F')][0]['Vcc']
    if (U, 'QQ-F') in efg: return efg[(U, 'QQ-F')][0]['Vcc']
    return min(x['Vcc'] for x in efg[(U, 'PQ-a')])
EU = sorted({u for u, c in efg})
EQ = {U: dict(a1g=efg[(U, 'a1g')][0]['dEQ'], Pst=efg[(U, 'PP-F')][0]['dEQ'],
              Qst=(efg[(U, 'QQ-F')][0]['dEQ'] if (U, 'QQ-F') in efg else max(x['dEQ'] for x in efg[(U, 'PQ-a')] if x['eta'] > 0.1)),
              Pav=K * vcc(U, 'P'), Qav=K * vcc(U, 'Q'), PQ=K * (vcc(U, 'P') + vcc(U, 'Q')) / 2) for U in EU}
# ---------- data file ----------
L = ['# fecl2_figs data. E_flip in meV/Fe; dE_Q in mm/s. Sources: fecl2_hp_ozet.txt (v1d), efg_sum.txt (efg v1.1)',
     '# U     a1g      PP       PQ       QQ    | dE_Q: a1g     P_static Q_static  P_C3avg  Q_C3avg  (P+Q)/2']
for U in sorted(set(Us) | set(EU)):
    f = ['%8.4f' % FLIP[(U, k)] if (U, k) in FLIP else '      - ' for k in ('a1g', 'PP', 'PQ', 'QQ')]
    e = ['%8.3f' % EQ[U][k] for k in ('a1g', 'Pst', 'Qst', 'Pav', 'Qav', 'PQ')] if U in EQ else []
    L.append('%-5s %s | %s' % (U, ' '.join(f), ' '.join(e)))
L.append('# experiment: M_s H_c %.3f, exchange part %.3f meV/Fe; dE_Q %.2f(%d) mm/s' % (EXP_FLIP, EXP_EX, EXP_EQ, round(EXP_EQ_ERR * 100)))
open(os.path.join(FD, 'fig_data.txt'), 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
# ---------- style ----------
C = {'a1g': '#2a78d6', 'PP': '#eb6834', 'PQ': '#1baf7a', 'QQ': '#eda100'}     # categorical slots 1-4 (validated, CVD-safe
MK = {'a1g': 'o', 'PP': 's', 'PQ': 'D', 'QQ': '^'}                             # with marker shapes as secondary encoding)
LAB = {'a1g': r'$a_{1g}$', 'PP': 'P–P', 'PQ': 'P–Q', 'QQ': 'Q–Q'}
INK, MUTED, GRID = '#1f1f1e', '#6b6a64', '#e4e3df'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED,
                     'ytick.color': MUTED, 'axes.linewidth': 0.8, 'legend.frameon': False, 'savefig.dpi': 300})
def axstyle(ax):
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
# ---------- Figure 1: E_flip vs U ----------
fig, ax = plt.subplots(figsize=(3.4, 2.8))
for k in ('a1g', 'PP', 'PQ', 'QQ'):
    xs = [U for U in Us if (U, k) in FLIP]
    ax.plot(xs, [FLIP[(U, k)] for U in xs], '-', color=C[k], lw=1.5, marker=MK[k], ms=5, mec='white', mew=0.8, label=LAB[k])
ax.plot([ULR], [E42], linestyle='none', marker='s', ms=6, mfc='white', mec=C['PP'], mew=1.4, label='P–P, 4.2 K lattice')
ax.plot([UUV], [EUV], linestyle='none', marker='*', ms=10, mfc=C['PP'], mec=INK, mew=0.7, label='P–P, DFT+U+V')
ax.axhline(EXP_FLIP, color=INK, lw=1.0, ls='--'); ax.axhline(EXP_EX, color=INK, lw=1.0, ls=':')
ax.text(6.0, EXP_FLIP - 0.012, r'$M_sH_c$ (exp.)', ha='right', va='top', fontsize=7.5, color=INK)
ax.text(6.0, EXP_EX + 0.012, 'exchange part (exp.)', ha='right', va='bottom', fontsize=7.5, color=INK)
ax.axvline(ULR, color=MUTED, lw=0.8, ls='-.'); ax.text(ULR - 0.04, 0.03, r'$U_{\rm LR}$', fontsize=7.5, color=MUTED, va='bottom', ha='right')
ax.set_xlabel(r'$U$ (eV)'); ax.set_ylabel(r'$E_{\rm flip}$ (meV/Fe)'); ax.set_xlim(2.85, 6.15); ax.set_ylim(0.0, 1.18)
axstyle(ax); ax.legend(fontsize=6.8, loc='upper right', ncol=2, handlelength=1.4, columnspacing=0.8, borderaxespad=0.2)
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(os.path.join(FD, 'fig1_eflip.' + e), bbox_inches='tight')
plt.show()
# ---------- Figure 2: quadrupole splitting vs U ((a) static solutions, (b) trigonally averaged, zoom on experiment) ----------
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(3.4, 4.4), sharex=True, gridspec_kw={'height_ratios': [1.25, 1]})
for ax in (ax1, ax2):
    ax.axhspan(EXP_EQ - EXP_EQ_ERR, EXP_EQ + EXP_EQ_ERR, color='#d9d8d3', lw=0); ax.axhline(EXP_EQ, color=INK, lw=1.0, ls='--')
    ax.axvline(ULR, color=MUTED, lw=0.8, ls='-.'); axstyle(ax)
ax1.axhline(0, color=MUTED, lw=0.6)
ax1.plot(EU, [EQ[U]['a1g'] for U in EU], '-', color=C['a1g'], marker='o', ms=5, mec='white', mew=0.8, lw=1.5, label=r'$a_{1g}$')
ax1.plot(EU, [EQ[U]['Pst'] for U in EU], '-', color=C['PP'], marker='s', ms=5, mec='white', mew=0.8, lw=1.5, label='P')
ax1.plot(EU, [EQ[U]['Qst'] for U in EU], '--', color=C['QQ'], marker='^', ms=5, mec='white', mew=0.8, lw=1.2, label='Q')
ax1.text(3.0, EXP_EQ + 0.15, 'exp. (4.2 K)', fontsize=7.5, color=INK, va='bottom')
ax1.set_ylabel(r'$\Delta E_Q$ (mm/s)'); ax1.set_ylim(-3.6, 3.8)
ax1.set_title('(a) static collinear solutions', fontsize=8.5, loc='left', color=INK)
ax1.legend(fontsize=7.5, loc='center right', bbox_to_anchor=(1.0, 0.35), handlelength=1.6)
ax2.plot(EU, [EQ[U]['Pav'] for U in EU], '-', color=C['PP'], marker='s', ms=5, mec='white', mew=0.8, lw=1.5, label='P')
ax2.plot(EU, [EQ[U]['Qav'] for U in EU], '-', color=C['QQ'], marker='^', ms=5, mec='white', mew=0.8, lw=1.5, label='Q')
ax2.plot(EU, [EQ[U]['PQ'] for U in EU], '-', color=C['PQ'], marker='D', ms=4.5, mec='white', mew=0.8, lw=1.5, label='(P + Q)/2')
ax2.text(6.08, EXP_EQ - 0.035, 'exp. (4.2 K)', ha='right', va='top', fontsize=7.5, color=INK)
ax2.set_ylabel(r'$\Delta E_Q$ (mm/s)'); ax2.set_ylim(1.2, 1.7); ax2.set_xlabel(r'$U$ (eV)'); ax2.set_xlim(2.85, 6.15)
ax2.set_title(r'(b) $C_3$-averaged: $V_{zz} = V_{cc}$, axis $\parallel c$', fontsize=8.5, loc='left', color=INK)
ax2.legend(fontsize=7.5, loc='upper left', ncol=3, handlelength=1.6, columnspacing=0.9, frameon=True, facecolor='white', edgecolor='none', framealpha=1.0)
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(os.path.join(FD, 'fig2_efg.' + e), bbox_inches='tight')
plt.show()
# ---------- check against the manuscript tables ----------
REF = {(4.47, 'PP'): 0.7461, (4.47, 'PQ'): 0.7214, (4.47, 'QQ'): 0.7608, (4.47, 'a1g'): 0.7687, (3.0, 'PQ'): 1.0270, (6.0, 'QQ'): 0.5233}
bad = [(k, FLIP.get(k), v) for k, v in REF.items() if FLIP.get(k) is None or abs(FLIP[k] - v) > 6e-4]
print('Tablo 2 kontrolu:', 'TAMAM' if not bad else bad)
print('->', FD)
