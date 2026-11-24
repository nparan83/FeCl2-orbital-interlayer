# fecl2_gen.py - FeCl2 (CdCl2 type, R-3m) collinear spin configurations for DFT+U exchange mapping (QE 7.2).
# Convention (same as FeF2 package): E = E0 + sum_bonds J_n S_i.S_j, J>0 = AFM. ASCII only. Needs numpy.
# Exp. cell: a = 3.603, c = 17.536 A, Cl z = 0.2543 (Wilkinson et al., Phys. Rev. 113, 497 (1959); AMCSD 0018640).
# Basis: A = a1-a2, B = a2-a3 (in plane, |A| = |B| = a), V = a1 (one layer up, rhombohedral vector).
# Base magnetic cell (A, B, 2V) = 2 Fe; supercell N = (n1,n2,n3) -> (n1 A, n2 B, n3 2V): diagonal, so
# commensurate Gamma-centred k = KBASE // N and FFT grid = base x N.
# Usage: python3 fecl2_gen.py stage <orb|relax|conv|chk|diag|soc> U z outdir
#        python3 fecl2_gen.py prod U outdir          (26 configs; reads settings.txt: z occ nosym ecw ecr kbase)
#        python3 fecl2_gen.py inter U outdir         (4 layer-uniform configs, collinear + SOC: interlayer energy)
#        python3 fecl2_gen.py select [n]             (cost-weighted D-optimal choice, used once to fix SELECTED)
import sys, os, itertools
import numpy as np
A0, C0, ZEXP = 3.603, 17.536, 0.2543
a1 = np.array([A0/2, -A0*np.sqrt(3)/6, C0/3]); a2 = np.array([0.0, A0/np.sqrt(3), C0/3])
a3 = np.array([-A0/2, -A0*np.sqrt(3)/6, C0/3])
PB = np.array([a1 - a2, a2 - a3, a1])
SH = [("J1", 0, 3.603), ("J2", 0, 6.241), ("J3", 0, 7.206), ("Jp1", 1, 6.204), ("Jp2", 1, 7.175),
      ("Jp3", 1, 8.029), ("Jpp1", 2, 11.874)]          # (name, layer offset, distance A); Jp = interlayer
PSF = {"Fe": "Fe.pbe-spn-kjpaw_psl.0.2.1.UPF", "Cl": "Cl.pbe-n-kjpaw_psl.0.3.0.UPF"}
CELLS = [(1,1,1), (2,1,1), (1,1,2), (3,1,1), (2,2,1), (2,1,2), (3,2,1)]
SELECTED = [
    "c111_uu", "c111_ud", "c211_uuud", "c211_uudd", "c211_uddu", "c112_uuud", "c112_uudd", "c311_uuuuud",
    "c311_uuuudd", "c311_uuudud", "c311_uuuddu", "c311_uuuddd", "c311_ududdu", "c321_uudduudddduu",
    "c321_udduudduduud", "c212_uudddduu", "c221_uuuuuddu", "c221_uuddudud", "c212_uuuddudd",
    "c321_uuddudduduud", "c212_uuududud", "c212_uuuuuuud", "c321_uuuuuudddduu", "c221_uuuddudd",
    "c212_uuuduudd", "c221_uuuduudd"]   # 26 configs, from: python3 fecl2_gen.py select 26

def shell_vectors():
    out = {s[0]: [] for s in SH}
    for n in itertools.product(range(-6, 7), repeat=3):
        R = np.array(n) @ PB; dl = int(round(R[2] / (C0/3))); d = np.linalg.norm(R)
        for nm, l, dd in SH:
            if abs(dl) == l and abs(d - dd) < 0.02: out[nm].append(np.array(n))
    return out
SV = shell_vectors()

def sites(N):
    return [(i, j, k) for i in range(N[0]) for j in range(N[1]) for k in range(2*N[2])]

def coeffs(N, sig):
    st = sites(N); idx = {s: t for t, s in enumerate(st)}; M = [N[0], N[1], 2*N[2]]; out = []
    for nm, _, _ in SH:
        tot = 0
        for t, s in enumerate(st):
            for v in SV[nm]:
                tot += sig[t] * sig[idx[tuple(int(x) for x in np.mod(np.array(s) + v, M))]]
        out.append(tot / 2.0 / len(st))        # bonds per Fe, sum sigma_i sigma_j
    return out

def name_of(N, sig):
    return "c%d%d%d_%s" % (N + ("".join("u" if x > 0 else "d" for x in sig),))

def pool():
    seen = {}; res = []
    for N in CELLS:
        nfe = 2*N[0]*N[1]*N[2]
        for bits in itertools.product((1, -1), repeat=nfe - 1):
            sig = (1,) + bits; cf = tuple(round(x, 6) for x in coeffs(N, sig))
            if cf in seen: continue
            seen[cf] = 1; res.append((name_of(N, sig), N, sig, cf))
    return res

def parse_name(nm):
    a, b = nm.split("_"); N = tuple(int(x) for x in a[1:4])
    return N, tuple(1 if ch == "u" else -1 for ch in b)

def select(target):
    # greedy D-optimal design for [1, J1..Jpp1], cost ~ nFe^1.5; all cells with <= 6 Fe are always kept
    P = pool(); X = lambda p: np.concatenate([[1.0], np.array(p[3])])
    ch = [p for p in P if len(p[2]) <= 6]; rest = [p for p in P if len(p[2]) > 6]
    while len(ch) < target:
        M = np.array([X(p) for p in ch]); G = M.T @ M + 1e-6*np.eye(M.shape[1])
        g = [np.log1p(X(p) @ np.linalg.solve(G, X(p))) / len(p[2])**1.5 for p in rest]
        ch.append(rest.pop(int(np.argmax(g))))
    M = np.array([X(p) for p in ch]); err = np.sqrt(np.diag(np.linalg.inv(M.T @ M)))[1:]
    print("n=%d  error amplification (per meV/Fe noise):" % len(ch), " ".join("%s %.3f" % (s[0], e) for s, e in zip(SH, err)))
    return [p[0] for p in ch]

def settings(path="settings.txt"):
    s = {}
    for fn in (path, "../" + path):
        if os.path.exists(fn):
            for l in open(fn):
                if "=" in l: k, v = l.strip().split("=", 1); s[k] = v
            break
    return s

def fft_lines(N, ecw, ecr):
    for fn in ("fft_base.txt", "../fft_base.txt"):
        if os.path.exists(fn):
            w = open(fn).read().split()
            if float(w[0]) != float(ecw) or float(w[1]) != float(ecr): return []
            b = [int(x) for x in w[2:8]]; M = [N[0], N[1], N[2]]
            d = [b[i] * M[i] for i in range(3)] + [b[3 + i] * M[i] for i in range(3)]
            return ["  nr1 = %d" % d[0], "  nr2 = %d" % d[1], "  nr3 = %d" % d[2],
                    "  nr1s = %d" % d[3], "  nr2s = %d" % d[4], "  nr3s = %d" % d[5]]
    return []

def omc_lines(occ):
    # minority channel (spin 2 for Fe1 = up, spin 1 for Fe2 = down): single minority electron put in
    # eigenvector 'occ' of the first-iteration ns (eigenvalues ascending). occ = 0 -> no control.
    L = []
    if occ <= 0: return L
    for sp, isp in ((1, 2), (2, 1)):
        for m in range(1, 6):
            L.append("  starting_ns_eigenvalue(%d,%d,%d) = %s" % (m, isp, sp, "1.0" if m == occ else "0.0"))
    return L

def write_input(name, N, sig, U, z, ecw, ecr, fn, occ=0, nosym=False, kb=(12, 12, 2), calc="scf", d3=True, maxstep=300, soc=None):
    # soc = None (collinear) or 'z' / 'x' (noncollinear + SOC, spins along c or in plane; FR pseudopotentials)
    if os.environ.get("FECL2_TESTCUT"): ecw, ecr = os.environ["FECL2_TESTCUT"].split(",")   # local test only
    if os.environ.get("FECL2_KTEST"): kb = tuple(int(x) for x in os.environ["FECL2_KTEST"].split(","))
    Lm = np.array([PB[0]*N[0], PB[1]*N[1], PB[2]*2*N[2]]); inv = np.linalg.inv(Lm); pos = []
    for (i, j, k), sg in zip(sites(N), sig):
        R = i*PB[0] + j*PB[1] + k*PB[2]
        pos.append(("Fe1" if sg > 0 else "Fe2", R))
        for s in (1, -1): pos.append(("Cl", R + np.array([0, 0, s*z*C0])))
    kk = [kb[0] // N[0], kb[1] // N[1], kb[2] // N[2]]
    L = ["&CONTROL", "  calculation = '%s'" % calc, "  prefix = '%s'" % name, "  outdir = './tmp_%s'" % name,
         "  pseudo_dir = '../pseudo'", "  verbosity = 'high'"]
    if calc == "relax": L += ["  forc_conv_thr = 1.0d-4", "  etot_conv_thr = 1.0d-6"]
    L += ["/", "&SYSTEM", "  ibrav = 0", "  nat = %d" % len(pos), "  ntyp = 3", "  ecutwfc = %s" % ecw,
          "  ecutrho = %s" % ecr] + fft_lines(N, ecw, ecr)
    if soc is None:
        L += ["  nspin = 2", "  starting_magnetization(1) = 0.8", "  starting_magnetization(2) = -0.8"] + omc_lines(occ)
    else:
        th, ph = (0.0, 0.0) if soc == "z" else (90.0, 0.0)
        L += ["  noncolin = .true.", "  lspinorb = .true.", "  starting_magnetization(1) = 0.8", "  starting_magnetization(2) = 0.8",
              "  angle1(1) = %.1f" % th, "  angle2(1) = %.1f" % ph,
              "  angle1(2) = %.1f" % (180.0 - th), "  angle2(2) = %.1f" % (ph + (180.0 if soc == "x" else 0.0))]
    L += ["  starting_magnetization(3) = 0.0", "  occupations = 'smearing'", "  smearing = 'mv'", "  degauss = 0.005"]
    if nosym: L += ["  nosym = .true."]
    if d3: L += ["  vdw_corr = 'dft-d3'"]
    L += ["/", "&ELECTRONS", "  conv_thr = %s" % os.environ.get("FECL2_CONV", "1.0d-10")]
    if calc == "relax": L += ["  diagonalization = 'cg'"]
    L += ["  mixing_beta = 0.3", "  electron_maxstep = %d" % maxstep, "/"]
    if calc == "relax": L += ["&IONS", "  ion_dynamics = 'bfgs'", "/"]
    pf = {k: (v.replace(".pbe-", ".rel-pbe-") if soc else v) for k, v in PSF.items()}
    L += ["ATOMIC_SPECIES", "Fe1 55.845 %s" % pf["Fe"], "Fe2 55.845 %s" % pf["Fe"], "Cl 35.453 %s" % pf["Cl"]]
    L += ["CELL_PARAMETERS angstrom"] + ["%14.8f %14.8f %14.8f" % tuple(v) for v in Lm]
    L += ["ATOMIC_POSITIONS crystal"]
    for sp, R in pos:
        f = np.mod(R @ inv + 1e-12, 1.0); L.append("%-3s %14.10f %14.10f %14.10f" % (sp, f[0], f[1], f[2]))
    L += ["K_POINTS automatic", "%d %d %d 0 0 0" % tuple(kk), "HUBBARD ortho-atomic", "U Fe1-3d %s" % U, "U Fe2-3d %s" % U]
    open(fn, "w").write("\n".join(L) + "\n")

INTER = ["c111_uu", "c111_ud", "c112_uuud", "c112_uudd"]      # layer-uniform: every Fe keeps its C3 site symmetry
DIAG = ["c211_uuud", "c211_uudd", "c311_uuuuud"]              # in-plane flips: C3 broken at Fe sites

def stage(st, U, z, od):
    os.makedirs(od, exist_ok=True); S = settings(); J = lambda n: os.path.join(od, n + ".in")
    afm, fm, b = (1, -1), (1, 1), (1, 1, 1)
    occ = int(S.get("occ", 0)); nos = S.get("nosym", "0") == "1"
    ecw, ecr = S.get("ecw", "90"), S.get("ecr", "1080"); kb = tuple(int(x) for x in S.get("kbase", "12,12,2").split(","))
    if st == "orb":       # orb0 = symmetric, no control; orbK = symmetric, minority electron in eigvec K;
        for nm, sg in (("afm", afm), ("fm", fm)):          # orbKn = nosym probe (AFM only, capped, may not converge)
            write_input("orb0_" + nm, b, sg, U, z, "90", "1080", J("orb0_" + nm), maxstep=150)
            for k in range(1, 6): write_input("orb%d_%s" % (k, nm), b, sg, U, z, "90", "1080", J("orb%d_%s" % (k, nm)), occ=k, maxstep=150)
        for k in range(1, 6): write_input("orb%dn_afm" % k, b, afm, U, z, "90", "1080", J("orb%dn_afm" % k), occ=k, nosym=True, maxstep=120)
    elif st == "relax":   # Cl z at fixed exp. cell, chosen orbital state, with and without D3
        write_input("relax_d3", b, afm, U, z, "90", "1080", J("relax_d3"), occ, nos, calc="relax")
        write_input("relax_nod3", b, afm, U, z, "90", "1080", J("relax_nod3"), occ, nos, calc="relax", d3=False)
    elif st == "conv":    # cutoff (k 12,12,2) and k (90/1080): interlayer FM-AFM only (C3-symmetric cells)
        for e in ("70", "90", "110"):
            for nm, sg in (("afm", afm), ("fm", fm)): write_input("cv_e%s_%s" % (e, nm), b, sg, U, z, e, str(int(e)*12), J("cv_e%s_%s" % (e, nm)), occ, nos)
        for kn, kv in (("k6", (6, 6, 2)), ("k18", (18, 18, 4))):
            for nm, sg in (("afm", afm), ("fm", fm)): write_input("cv_%s_%s" % (kn, nm), b, sg, U, z, "90", "1080", J("cv_%s_%s" % (kn, nm)), occ, nos, kv)
    elif st == "chk":     # commensurate-cell check (1x1x2 vs 1x1x1) + Cl position sensitivity
        for nm, N, sg in (("chk111_afm", b, afm), ("chk111_fm", b, fm), ("chk112_afm", (1, 1, 2), (1, -1, 1, -1)),
                          ("chk112_fm", (1, 1, 2), (1, 1, 1, 1))):
            write_input(nm, N, sg, U, z, ecw, ecr, J(nm), occ, nos, kb)
        for nm, sg in (("zexp_afm", afm), ("zexp_fm", fm)): write_input(nm, b, sg, U, ZEXP, ecw, ecr, J(nm), occ, nos, kb)
    elif st == "diag":    # does the a1g state survive when C3 is broken at the Fe site? (capped, no retry)
        for nm in DIAG:
            N, sg = parse_name(nm); write_input(nm, N, sg, U, z, ecw, ecr, J(nm), occ, nos, kb, maxstep=200)
    elif st == "soc":     # noncollinear + SOC test: interlayer energy, anisotropy, and the C3-broken config
        for nm, N, sg, d in (("soc_afm_z", b, afm, "z"), ("soc_fm_z", b, fm, "z"), ("soc_afm_x", b, afm, "x"),
                             ("soc_c211_uuud_z", (2, 1, 1), (1, 1, 1, -1), "z")):
            write_input(nm, N, sg, U, z, ecw, ecr, J(nm), kb=kb, maxstep=200, soc=d)
        for nm, sg in (("soc_afm_zk", afm), ("soc_fm_zk", fm)):      # k check of the small SOC interlayer energy
            write_input(nm, b, sg, U, z, ecw, ecr, J(nm), kb=(18, 18, 4), maxstep=200, soc="z")
    print("stage %s inputs written: %s" % (st, od))

def prod(U, od, names=None, soc=False):
    # soc=True also writes 'soc_<name>.in' (noncollinear + SOC, spins along c) next to each collinear input
    S = settings(); os.makedirs(od, exist_ok=True); names = names or SELECTED
    z = float(S["z"]); occ = int(S.get("occ", 0)); nos = S.get("nosym", "0") == "1"
    ecw, ecr = S.get("ecw", "90"), S.get("ecr", "1080"); kb = tuple(int(x) for x in S.get("kbase", "12,12,2").split(","))
    with open(os.path.join(od, "configs.dat"), "w") as g:
        g.write("# name nFe " + " ".join(s[0] for s in SH) + "  (bonds per Fe, sum sigma_i sigma_j)\n")
        for nm in names:
            N, sig = parse_name(nm)
            write_input(nm, N, sig, U, z, ecw, ecr, os.path.join(od, nm + ".in"), occ, nos, kb)
            if soc: write_input("soc_" + nm, N, sig, U, z, ecw, ecr, os.path.join(od, "soc_" + nm + ".in"), kb=kb, soc="z")
            g.write("%-30s %3d " % (nm, len(sig)) + " ".join("%8.4f" % x for x in coeffs(N, sig)) + "\n")
    print("configs:", len(names), "dir:", od)

if __name__ == "__main__":
    if sys.argv[1] == "select": print(" ".join(select(int(sys.argv[2]) if len(sys.argv) > 2 else 28)))
    elif sys.argv[1] == "stage": stage(sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5])
    elif sys.argv[1] == "prod": prod(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "inter": prod(sys.argv[2], sys.argv[3], INTER, soc=True)
