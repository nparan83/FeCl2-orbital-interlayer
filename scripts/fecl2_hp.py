# fecl2_hp.py - FeCl2: self-consistent linear-response U (hp.x, DFPT, ortho-atomic) in the C3-broken P orbital
# state (AFM 6-atom cell, nosym), then E_flip at U_LR with the v1c machinery. ASCII only. Needs numpy.
# Run from the FeCl2 directory (fecl2_gen.py, fecl2_eg.py, settings.txt, fft_base.txt, pseudo/, EG/ from v1c).
#   python3 fecl2_hp.py seed U         -> HP/U<U>/s_<seed>.in (no D3: density-independent, does not enter the response)
#   python3 fecl2_hp.py pick D         -> lowest-energy converged PP run in D -> D/pick.txt, D/hpscf2.in; exit 1 if none
#   python3 fecl2_hp.py chk D          -> D/hpscf2.out (fixed occupations) converged and still PP; exit 1 if not
#   python3 fecl2_hp.py uout D TAG     -> U(Fe1), U(Fe2) from D/Hubbard_parameters_TAG.dat; prints mean, appends hp_scf.dat
#   python3 fecl2_hp.py flip U         -> EG/eg_U<U>_* inputs (v1c seeds, D3) + U<U>/c111_u[du].in (a1g, symmetric, occ=1)
#   python3 fecl2_hp.py list U main|fill
#   python3 fecl2_hp.py sum U          -> fecl2_eg summary including U (E_flip per orbital class, a1g reference)
# P = minority orbital of the v1c reference run (fecl2_eg.load(): eg_U4.0_afm_o22, PP-F); fallback = its printed vector.
# PP test: both Fe within 0.99 of a site-symmetry image of P (the Q partner has ~0.24 z2 and overlaps only ~0.97).
import sys, os, re
import numpy as np
import fecl2_gen as g
import fecl2_eg as e
RY = 13605.693122994
SEEDS = ["o22", "o33", "o23", "o22r", "o33r"]
PFALL = np.array([0.000, -0.299, -0.518, 0.694, 0.401])   # fecl2_eg_ozet.txt (v1c, 12.11.2026), reference orbital P

def pref():
    try:
        R, T, tn = e.load()
        if T is not None: return T[0], tn
    except Exception: pass
    return PFALL / np.linalg.norm(PFALL), "fallback"

def state(r, P):
    a = r["atoms"]
    if len(a) != 2: return "-", 0.0, 0.0
    if min(x["n1"] - x["n2"] for x in a) < 0.5: return "split", 0.0, 0.0
    if min(x["v"][0] ** 2 for x in a) > 0.8: return "a1g", 0.0, 0.0
    ov = min(max(abs(float(np.dot(x["v"], G @ P))) for G in e.IMG) for x in a)
    o12 = abs(float(np.dot(a[0]["v"], a[1]["v"])))
    return ("PP-" + ("F" if o12 >= 0.97 else "R") if ov > 0.99 else "nonPP"), ov, o12

def seed(U):
    S = g.settings(); z = float(S["z"]); kb = tuple(int(x) for x in S["kbase"].split(","))
    D = os.path.join("HP", "U" + U); os.makedirs(D, exist_ok=True)
    for o in SEEDS:
        n = "s_" + o; fn = os.path.join(D, n + ".in"); rob = o.endswith("r"); i1, i2 = int(o[1]), int(o[2])
        g.write_input(n, (1, 1, 1), (1, -1), U, z, S["ecw"], S["ecr"], fn, occ=0, nosym=True, kb=kb, d3=False, maxstep=300 if rob else 200)
        t = open(fn).read()
        L = ["  starting_ns_eigenvalue(%d,%d,%d) = %s" % (m, isp, ityp, "1.0" if m == idx else "0.0")
             for ityp, isp, idx in ((1, 2, i1), (2, 1, i2)) for m in range(1, 6)]          # minority channel, AFM
        key = "  starting_magnetization(3) = 0.0"; assert key in t
        t = t.replace(key, key + "\n" + "\n".join(L)).replace("prefix = '%s'" % n, "prefix = 'hp'")
        t = t.replace("pseudo_dir = '../pseudo'", "pseudo_dir = '../../pseudo'")
        t = t.replace("&ELECTRONS", "&ELECTRONS\n  startingwfc = 'atomic'" + ("\n  diagonalization = 'cg'\n  mixing_ndim = 12" if rob else ""))
        if rob: t = t.replace("mixing_beta = 0.3", "mixing_beta = 0.2")
        h, p = t.split("ATOMIC_POSITIONS crystal\n"); pl, k = p.split("K_POINTS", 1); pl = pl.rstrip("\n").split("\n")
        pl = [l for l in pl if l.startswith("Fe")] + [l for l in pl if not l.startswith("Fe")]   # hp.x: Hubbard atoms first
        open(fn, "w").write(h + "ATOMIC_POSITIONS crystal\n" + "\n".join(pl) + "\nK_POINTS" + k)
    print(D)

def pick(D):
    P, tn = pref(); rows = []
    for o in SEEDS:
        r = e.parse(os.path.join(D, "s_%s.out" % o))
        if r["ok"]: k, ov, o12 = state(r, P); rows.append((r["E"], o, k, ov, o12))
    with open(os.path.join(D, "seeds.txt"), "w") as f:
        f.write("# reference P from %s: %s\n" % (tn, " ".join("%.3f" % x for x in P)))
        for E, o, k, ov, o12 in sorted(rows):
            f.write("s_%s %-6s ov=%.3f o12=%.3f E-Emin=%.2f meV/Fe\n" % (o, k, ov, o12, (E - min(rows)[0]) / 2 * RY))
    pp = sorted(x for x in rows if x[2].startswith(os.environ.get("HP_ACCEPT", "PP")))   # HP_ACCEPT: local code-path test only
    if not pp: return 1
    E, o, k, ov, o12 = pp[0]
    open(os.path.join(D, "pick.txt"), "w").write("s_%s %s %.3f %.10f\n" % (o, k, ov, E))
    t = open(os.path.join(D, "s_%s.in" % o)).read()
    t = t.replace("  occupations = 'smearing'\n  smearing = 'mv'\n  degauss = 0.005\n", "  occupations = 'fixed'\n  tot_magnetization = 0\n")
    t = re.sub(r"  starting_ns_eigenvalue.*\n", "", t).replace("startingwfc = 'atomic'", "startingwfc = 'file'\n  startingpot = 'file'")
    t = t.replace("outdir = './tmp_s_%s'" % o, "outdir = './tmp_hp'")
    assert "occupations = 'fixed'" in t and "tmp_hp" in t
    open(os.path.join(D, "hpscf2.in"), "w").write(t)
    print("s_%s %s ov=%.3f" % (o, k, ov)); return 0

def chk(D):
    # exit 0: fixed-occupation scf converged in the picked class -> hp.x on tmp_hp; exit 1: fall back to the smearing state
    P, tn = pref(); w = open(os.path.join(D, "pick.txt")).read().split()
    r = e.parse(os.path.join(D, "hpscf2.out")); k, ov, o12 = state(r, P) if r["ok"] else ("NOTCONV", 0.0, 0.0)
    dE = (r["E"] - float(w[3])) / 2 * RY if r["ok"] else float("nan"); ok = k == w[1]
    open(os.path.join(D, "chk.txt"), "w").write("mode=%s hpscf2=%s ov=%.3f dE(fixed-smear)=%.4f meV/Fe seed=%s %s\n" % (
        "fixed" if ok else "smear", k, ov, dE, w[0], w[1]))
    return 0 if ok else 1

def uout(D, tag):
    fn = os.path.join(D, "Hubbard_parameters_%s.dat" % tag); U = {}
    if os.path.exists(fn):
        for l in open(fn):
            x = l.split()
            if len(x) >= 8 and x[2] in ("Fe1", "Fe2") and x[6] == "3d": U.setdefault(x[2], float(x[7]))
    if len(U) != 2: print("NA"); return
    c = open(os.path.join(D, "chk.txt")).read().split()
    um = 0.5 * (U["Fe1"] + U["Fe2"])
    line = "U_in=%s %s U(Fe1)=%.4f U(Fe2)=%.4f U_out=%.4f %s %s %s %s\n" % (D.split("U")[-1], tag, U["Fe1"], U["Fe2"], um, c[0], c[3], c[4], c[5])
    if not (os.path.exists("hp_scf.dat") and line in open("hp_scf.dat").read()):      # resubmission: no duplicate lines
        with open("hp_scf.dat", "a") as f: f.write(line)
    print("%.4f" % um)

def flip(U):
    e.ULIST = [U]; e.gen()
    S = g.settings(); z = float(S["z"]); kb = tuple(int(x) for x in S["kbase"].split(","))
    os.makedirs("U" + U, exist_ok=True)
    for nm, sg in (("c111_ud", (1, -1)), ("c111_uu", (1, 1))):      # a1g reference: as v1 inter (symmetric, occ from settings)
        g.write_input(nm, (1, 1, 1), sg, U, z, S["ecw"], S["ecr"], os.path.join("U" + U, nm + ".in"), int(S.get("occ", 0)), S.get("nosym", "0") == "1", kb)

if __name__ == "__main__":
    md = sys.argv[1]
    if md == "seed": seed(sys.argv[2])
    elif md == "pick": sys.exit(pick(sys.argv[2]))
    elif md == "chk": sys.exit(chk(sys.argv[2]))
    elif md == "uout": uout(sys.argv[2], sys.argv[3])
    elif md == "flip": flip(sys.argv[2])
    elif md in ("list", "sum"):
        U = sys.argv[2]; e.ULIST = [u for u in ["4.0", "3.0", "5.0", "6.0"] if u != U] + [U]
        if md == "sum": e.summary()
        elif sys.argv[3] == "fill":
            R, T, _ = e.load(); print(" ".join(n for n in e.need(R, T) if n.split("_")[1] == "U" + U))
        else: print(" ".join(n for n in e.names("main") if n.split("_")[1] == "U" + U))
