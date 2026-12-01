# fecl2_s1.py - FeCl2 stage-1 controls (JPCM review). ASCII only. Needs numpy. Run from the FeCl2 directory.
#   python3 fecl2_s1.py gen            -> S1/SOC, S1/STR, S1/HPA, S1/HPF inputs (templates: SOC2/, EG/, HP/U4.47/)
#   python3 fecl2_s1.py pick D CLASS   -> lowest converged seed of CLASS (a1g | PP) in D -> D/pick.txt, D/hpscf2.in
#   python3 fecl2_s1.py chk D          -> D/hpscf2.out converged and still in the picked class (exit 0) or not (exit 1)
#   python3 fecl2_s1.py relaxed        -> S1/STR/r_afm.in, r_fm.in from the final positions of S1/STR/rlx_afm.out
#   python3 fecl2_s1.py sum            -> s1_ozet.txt (all stage-1 numbers)
import sys, os, re, glob
import numpy as np
import fecl2_eg as e
import fecl2_hp as h
RY = 13605.693122994
ULR = "4.47"
FA, FC = 3.583 / 3.603, 17.445 / 17.536         # 4.2 K lattice (Birgeneau et al. 1972: a = 3.583, c(2 layers x 3) = 34.89 A)
UJ, JH = "5.37", "0.9"                          # Liechtenstein DFT+U+J with U - J = U_LR; J_H as Lu et al. (monolayer, 0.9 eV)
FIT = (-1.0410, 0.0427)                         # V_cc = A*X + B from 38 collinear GIPAW tensors (scripts/efg_occ_calib.py)
MMS = 37.594 / 2 / 11.6248                      # mm/s per a.u. of V_cc (Q = 0.16 b)

def rd(p): return open(p).read()
def wr(p, t): os.makedirs(os.path.dirname(p), exist_ok=True); open(p, "w").write(t)
def sub(t, a, b): assert a in t, a; return t.replace(a, b)

def ren(t, old, new):
    return t.replace("prefix = '%s'" % old, "prefix = '%s'" % new).replace("outdir = './tmp_%s'" % old, "outdir = './tmp_%s'" % new)

def ns_lines(pairs):
    return "\n".join("  starting_ns_eigenvalue(%d,%d,%d) = %s" % (m, isp, ity, "1.0" if m == idx else "0.0")
                     for ity, isp, idx in pairs for m in range(1, 6))

def gen():
    # --- SOC: U_LR pair, k 12x12x2 at U = 4, SOC-off noncollinear control (same FR datasets), nosym pair at U = 4
    for o in ("afm", "fm"):
        t0 = rd("SOC2/soc_%s_z.in" % o).replace("pseudo_dir = '../pseudo'", "pseudo_dir = '../../pseudo'")
        n0 = "soc_%s_z" % o
        t = ren(t0, n0, "u447_" + o); t = sub(t, "U Fe1-3d 4.0\nU Fe2-3d 4.0", "U Fe1-3d %s\nU Fe2-3d %s" % (ULR, ULR))
        wr("S1/SOC/u447_%s.in" % o, t)
        wr("S1/SOC/k12_%s.in" % o, sub(ren(t0, n0, "k12_" + o), "6 6 2 0 0 0", "12 12 2 0 0 0"))
        tn = sub(ren(t0, n0, "nc_" + o), "lspinorb = .true.", "lspinorb = .false.")   # QE 7.2: FR-PAW needs lspinorb -> scalar PAW
        wr("S1/SOC/nc_%s.in" % o, tn.replace(".rel-pbe-", ".pbe-"))
        wr("S1/SOC/nsy_%s.in" % o, sub(ren(t0, n0, "nsy_" + o), "  occupations = 'smearing'", "  nosym = .true.\n  occupations = 'smearing'"))
    # --- structure and Hund's J (collinear, P-P from the v1c seeds, a1g from o11), all at U_LR, D3
    src = {"afm": "EG/eg_U%s_afm_o33.in" % ULR, "fm": "EG/eg_U%s_fm_o22.in" % ULR}
    a1g = {"afm": "EG/eg_U%s_afm_o11.in" % ULR, "fm": "EG/eg_U%s_fm_o11.in" % ULR}
    for o, f in src.items():
        t0 = rd(f).replace("pseudo_dir = '../pseudo'", "pseudo_dir = '../../pseudo'"); n0 = os.path.basename(f)[:-3]
        c, rest = t0.split("CELL_PARAMETERS angstrom\n"); v, p = rest.split("ATOMIC_POSITIONS", 1)
        V = np.array([[float(x) for x in l.split()] for l in v.strip().split("\n")]); V[:, :2] *= FA; V[:, 2] *= FC
        wr("S1/STR/lt_%s.in" % o, ren(c, n0, "lt_" + o) + "CELL_PARAMETERS angstrom\n" +
           "\n".join("%14.8f %14.8f %14.8f" % tuple(r) for r in V) + "\nATOMIC_POSITIONS" + p)
        hj = "U Fe1-3d %s\nU Fe2-3d %s\nJ Fe1-3d %s\nJ Fe2-3d %s" % (UJ, UJ, JH, JH)
        wr("S1/STR/jP_%s.in" % o, sub(ren(t0, n0, "jP_" + o), "U Fe1-3d %s\nU Fe2-3d %s" % (ULR, ULR), hj))
        ta = rd(a1g[o]).replace("pseudo_dir = '../pseudo'", "pseudo_dir = '../../pseudo'"); na = os.path.basename(a1g[o])[:-3]
        wr("S1/STR/jA_%s.in" % o, sub(ren(ta, na, "jA_" + o), "U Fe1-3d %s\nU Fe2-3d %s" % (ULR, ULR), hj))
        if o == "afm":
            t = ren(t0, n0, "rlx_afm"); t = sub(t, "calculation = 'scf'", "calculation = 'relax'\n  forc_conv_thr = 1.0d-4\n  etot_conv_thr = 1.0d-6")
            t = sub(t, "/\nATOMIC_SPECIES", "/\n&IONS\n  ion_dynamics = 'bfgs'\n/\nATOMIC_SPECIES")
            wr("S1/STR/rlx_afm.in", t)
    # --- hp.x in other states at U_in = U_LR: a1g AFM (HPA) and P-P FM (HPF); template = HP/U4.47/s_o33.in (fecl2_hp.py seed)
    t0 = rd("HP/U%s/s_o33.in" % ULR); old = re.findall(r"  starting_ns_eigenvalue.*\n", t0)
    blk = "".join(old)
    t = sub(t0, blk, ns_lines([(1, 2, 1), (2, 1, 1)]) + "\n")
    wr("S1/HPA/s_o11.in", t.replace("outdir = './tmp_s_o33'", "outdir = './tmp_s_o11'"))
    wr("S1/HPA/s_y11.in", sub(t.replace("outdir = './tmp_s_o33'", "outdir = './tmp_s_y11'"), "  nosym = .true.\n", ""))  # C3 kept by symmetry
    tf = sub(t0, "starting_magnetization(2) = -0.8", "starting_magnetization(2) = 0.8")
    for i in (2, 3):
        t = sub(tf, blk, ns_lines([(1, 2, i), (2, 2, i)]) + "\n")
        wr("S1/HPF/s_o%d%d.in" % (i, i), t.replace("outdir = './tmp_s_o33'", "outdir = './tmp_s_o%d%d'" % (i, i)))
    print("S1 inputs:", " ".join(sorted(glob.glob("S1/*/*.in"))))

def cls(r):
    P, _ = h.pref(); k, ov, o12 = h.state(r, P)
    return "PP" if k.startswith("PP") else k, ov

def pick(D, want):
    rows = []
    for f in sorted(glob.glob(os.path.join(D, "s_*.out"))):
        r = e.parse(f)
        if r["ok"]: k, ov = cls(r); rows.append((r["E"], os.path.basename(f)[:-4], k, ov))
    open(os.path.join(D, "seeds.txt"), "w").write("".join("%s %s ov=%.3f E=%.8f\n" % (n, k, ov, E) for E, n, k, ov in sorted(rows)))
    ok = sorted(x for x in rows if x[2] == want)
    if not ok: return 1
    E, n, k, ov = ok[0]; fm = "HPF" in D
    open(os.path.join(D, "pick.txt"), "w").write("%s %s %.3f %.10f\n" % (n, k, ov, E))
    t = rd(os.path.join(D, n + ".in"))
    t = sub(t, "  occupations = 'smearing'\n  smearing = 'mv'\n  degauss = 0.005\n",
            "  occupations = 'fixed'\n  tot_magnetization = %d\n" % (8 if fm else 0))
    t = re.sub(r"  starting_ns_eigenvalue.*\n", "", t).replace("startingwfc = 'atomic'", "startingwfc = 'file'\n  startingpot = 'file'")
    t = t.replace("outdir = './tmp_%s'" % n, "outdir = './tmp_hp'")
    wr(os.path.join(D, "hpscf2.in"), t); print(n, k); return 0

def chk(D):
    w = rd(os.path.join(D, "pick.txt")).split(); r = e.parse(os.path.join(D, "hpscf2.out"))
    k = cls(r)[0] if r["ok"] else "NOTCONV"
    dE = (r["E"] - float(w[3])) / 2 * RY if r["ok"] else float("nan")
    open(os.path.join(D, "chk.txt"), "w").write("mode=%s hpscf2=%s dE(fixed-smear)=%.4f meV/Fe seed=%s %s\n" % (
        "fixed" if k == w[1] else "smear", k, dE, w[0], w[1]))
    return 0 if k == w[1] else 1

def relaxed():
    t = rd("S1/STR/rlx_afm.out")
    if "bfgs converged" not in t and "End of BFGS" not in t: print("RELAX YOK"); return 1
    p = t.split("Begin final coordinates")[1].split("End final coordinates")[0]
    pos = p.split("ATOMIC_POSITIONS")[1].split("\n", 1)[1].strip()
    for o, f in (("afm", "S1/STR/rlx_afm.in"), ("fm", "EG/eg_U%s_fm_o22.in" % ULR)):
        t0 = rd(f).replace("pseudo_dir = '../pseudo'", "pseudo_dir = '../../pseudo'")
        n0 = os.path.basename(f)[:-3]
        t0 = t0.replace("calculation = 'relax'\n  forc_conv_thr = 1.0d-4\n  etot_conv_thr = 1.0d-6", "calculation = 'scf'")
        t0 = t0.replace("&IONS\n  ion_dynamics = 'bfgs'\n/\n", "")
        a, b = t0.split("ATOMIC_POSITIONS crystal\n"); k = b[b.index("K_POINTS"):]
        wr("S1/STR/r_%s.in" % o, ren(a, n0, "r_" + o) + "ATOMIC_POSITIONS crystal\n" + pos + "\n" + k)
    print(pos); return 0

def occ10(t):
    # SOC/noncollinear: diagonal of the 10x10 |n| block of each Fe (last HUBBARD block) -> z2 minority weight, X
    out = []; blk = t[t.rfind("HUBBARD OCCUPATIONS"):]
    for m in re.finditer(r"occupations, \| n_\(i1, i2\)\^\(sigma1, sigma2\) \|:\n((?:\s+\d\.\d+.*\n){10})", blk):
        d = np.diag(np.array([[float(x) for x in r.split()] for r in m.group(1).strip().split("\n")]))
        q = np.array([2., 1, 1, -2, -2]); up, dn = d[:5], d[5:]; mino = dn if up.sum() > dn.sum() else up
        out.append((mino[0], up @ q + dn @ q))
    return out

def flip(fa, ff):
    A, F = e.parse(fa), e.parse(ff)
    if not (A["ok"] and F["ok"]): return None, A, F
    return (F["E"] - A["E"]) / 2 * RY, A, F

def summary():
    L = ["# FeCl2 stage 1 (JPCM review controls). E_flip = [E(FM) - E(AFM)]/2 per Fe (2-Fe cell), meV/Fe.",
         "# Reference (production, collinear Dudarev, U_LR = 4.47): a1g 0.7687, P-P 0.7461; U = 4: a1g 0.8654, P-P 0.8367; SOC U = 4: 6.0596"]
    L.append("== SOC / noncollinear (symmetric cell unless nsy)")
    for tag, lab in (("u447", "SOC U=4.47 k6x6x2"), ("k12", "SOC U=4 k12x12x2"), ("nc", "noncollinear NO SOC U=4 (scalar PAW)"),
                     ("nsy", "SOC U=4 nosym")):
        fa, ff = "S1/SOC/%s_afm.out" % tag, "S1/SOC/%s_fm.out" % tag
        ef, A, F = flip(fa, ff)
        s = "%-34s " % lab
        s += ("E_flip = %.4f" % ef) if ef is not None else "E_flip = -  (afm ok=%s fm ok=%s)" % (A["ok"], F["ok"])
        for nm, r, f in (("AFM", A, fa), ("FM", F, ff)):
            if os.path.exists(f):
                t = rd(f); o = occ10(t); ts = r["TS"]
                s += " | %s it=%d -TS=%s" % (nm, r["it"], "%.1e" % ts if ts is not None else "-")
                if o: s += " z2min=%.3f X=%+.3f dEQ(est)=%+.2f" % (o[0][0], o[0][1], (FIT[0] * o[0][1] + FIT[1]) * MMS)
                g = glob.glob("S1/SOC/gap_%s_%s.txt" % (tag, nm.lower()))
                if g: s += " gap=" + rd(g[0]).split("gap=")[1].split()[0]
        L.append(s)
        for nm in ("afm", "fm"):
            f = "S1/SOC/lz_%s_%s.txt" % (tag, nm)
            if os.path.exists(f): L += ["   " + l for l in rd(f).strip().split("\n") if l.startswith("Fe")]
    L.append("== collinear structure / Hund J at U_LR (D3)")
    for tag, lab in (("lt", "P-P, 4.2 K lattice"), ("r", "P-P, positions relaxed in P-P AFM"), ("jP", "P-P, Liechtenstein U=5.37 J=0.9"),
                     ("jA", "a1g, Liechtenstein U=5.37 J=0.9")):
        ef, A, F = flip("S1/STR/%s_afm.out" % tag, "S1/STR/%s_fm.out" % tag)
        ca = cls(A)[0] if A["ok"] else "-"; cf = cls(F)[0] if F["ok"] else "-"
        L.append("%-36s E_flip = %s  class AFM %s / FM %s  -TS %s/%s%s" % (lab, "%.4f" % ef if ef is not None else "-", ca, cf, A["TS"], F["TS"],
                 "   <-- SINIF FARKLI, E_flip gecersiz" if ef is not None and ca != cf else ""))
    if os.path.exists("S1/STR/rlx_afm.out"):
        t = rd("S1/STR/rlx_afm.out"); fr = re.findall(r"Total force =\s+(\S+)", t)
        L.append("relax P-P AFM: steps %d, total force first/last %s / %s Ry/bohr; E_relax - E_start = %s meV/Fe" % (
            len(re.findall(r"^!", t, re.M)), fr[0] if fr else "-", fr[-1] if fr else "-",
            "%.2f" % ((e.parse("S1/STR/rlx_afm.out")["E"] - float(re.findall(r"^!\s+total energy\s+=\s+(\S+)", t, re.M)[0])) / 2 * RY)
            if re.findall(r"^!", t, re.M) else "-"))
        m = re.search(r"Begin final coordinates(.*?)End final coordinates", t, re.S)
        if m: L += ["   " + l for l in m.group(1).strip().split("\n")]
    L.append("== linear-response U at U_in = 4.47 (hp.x, find_atpert = 4)")
    for D, lab in (("HP/U4.47", "P-P AFM"), ("S1/HPA", "a1g AFM"), ("S1/HPF", "P-P FM")):
        for tag in ("q1", "qz"):
            fn = os.path.join(D, "Hubbard_parameters_%s.dat" % tag); U = {}
            if os.path.exists(fn):
                for l in open(fn):
                    x = l.split()
                    if len(x) >= 8 and x[2] in ("Fe1", "Fe2") and x[6] == "3d": U.setdefault(x[2], float(x[7]))
            c = rd(os.path.join(D, "chk.txt")).strip() if os.path.exists(os.path.join(D, "chk.txt")) else "-"
            if U: L.append("%-8s %s  U(Fe1)=%.4f U(Fe2)=%.4f  [%s]" % (lab, tag, U.get("Fe1", 0), U.get("Fe2", 0), c))
    open("s1_ozet.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))

if __name__ == "__main__":
    md = sys.argv[1]
    if md == "gen": gen()
    elif md == "pick": sys.exit(pick(sys.argv[2], sys.argv[3]))
    elif md == "chk": sys.exit(chk(sys.argv[2]))
    elif md == "relaxed": sys.exit(relaxed())
    elif md == "sum": summary()
