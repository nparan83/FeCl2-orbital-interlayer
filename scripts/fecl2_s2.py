# fecl2_s2.py - FeCl2 stage 2a: self-consistent DFT+U+V (hp.x, ortho-atomic). U on Fe 3d, V between Fe 3d and its
# six nearest Cl 3p (each bond its own V: the P state breaks C3). AFM 6-atom cell, nosym, P-P state; then E_flip.
# Run from the FeCl2 directory (needs fecl2_eg.py, fecl2_hp.py, fecl2_gen.py, HP/U4.47/s_o*.in, EG/eg_U4.47_*.in).
#   python3 fecl2_s2.py card0 U OUT       -> start card: U(Fe) = U, V(Fe 3d - Cl 3p) = 1e-8 (hp.x computes V only if present)
#   python3 fecl2_s2.py gen D CARD        -> D/s_o22,o33,o23,o22r,o33r.in (HP/U4.47 seeds) with the card
#   python3 fecl2_s2.py pick D | chk D    -> as fecl2_hp.py (lowest PP seed -> hpscf2.in; fixed-occupation check)
#   python3 fecl2_s2.py next D OUT        -> D/HUBBARD_q1.dat (hp.x) -> OUT; prints U(Fe1) U(Fe2) and the six V per Fe
#   python3 fecl2_s2.py qcmp D            -> HUBBARD_q1.dat vs HUBBARD_q2.dat -> S2/UV/hp_q2_check.txt
#   python3 fecl2_s2.py dU A B            -> exit 0 if every |dU|, |dV| between cards A and B < 0.05 eV
#   python3 fecl2_s2.py flip CARD         -> S2/FLIP/*.in from EG/eg_U4.47_* (D3, production seeds) with the card
#   python3 fecl2_s2.py sum               -> s2_ozet.txt
# A card is stored with the geometry it refers to (HP seed order: Fe1 Fe2 Cl x4). Writing it into another input maps
# every V by its Fe -> Cl bond vector (tolerance 0.02 A), so atom order and supercell indices of that input are recomputed.
# Supercell index = QE 7.2 intersite_V.f90: 1..nat for the cell, then for nx, ny, nz = -1..1 (000 skipped, z fastest)
# one block of nat atoms -> index = ic*nat + b. hp.x (lmin = 2, num_neigh = 6) writes HUBBARD.dat in the same convention.
import sys, os, re, glob
import numpy as np
RY = 13605.693122994; TOL = 0.05
SEEDS = ("o22", "o33", "o23", "o22r", "o33r")
TMPL = "HP/U4.47/s_o33.in"
SC = [(0, 0, 0)] + [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)]

def rd(p): return open(p).read()
def wr(p, t): os.makedirs(os.path.dirname(p) or ".", exist_ok=True); open(p, "w").write(t)

def geom(t):
    c = t.split("CELL_PARAMETERS angstrom\n")[1].split("ATOMIC_POSITIONS")[0]
    A = np.array([[float(x) for x in l.split()] for l in c.strip().split("\n")])
    P = [l.split() for l in t.split("ATOMIC_POSITIONS crystal\n")[1].split("K_POINTS")[0].strip().split("\n")]
    return A, [p[0] for p in P], np.array([[float(x) for x in p[1:4]] for p in P]) @ A

def scpos(A, X, idx):   # Cartesian position of supercell atom idx (1-based)
    ic, b = divmod(idx - 1, len(X)); return X[b] + np.array(SC[ic]) @ A

def nbrs(t, n=6):       # {Fe atom index: [(distance, sc index, bond vector)] for its n nearest Cl}
    A, sp, X = geom(t); out = {}
    for a in range(len(sp)):
        if not sp[a].startswith("Fe"): continue
        d = [(np.linalg.norm(scpos(A, X, j) - X[a]), j, scpos(A, X, j) - X[a])
             for j in range(1, 27 * len(sp) + 1) if sp[(j - 1) % len(sp)] == "Cl"]
        out[a + 1] = sorted(d, key=lambda x: x[0])[:n]
    return sp, out

def parse_card(txt, t):  # -> {"U": {label: U}, "V": [(label, bond vector, V)]}
    A, sp, X = geom(t); U, V = {}, []
    for l in txt.split("\n"):
        w = l.split()
        if len(w) != 6 or w[0] != "V" or not (w[1].startswith("Fe") and w[2].split("-")[0] in ("Cl", w[1].split("-")[0])): continue
        i, j, v = int(w[3]), int(w[4]), float(w[5].lower().replace("d", "e")); lab = w[1].split("-")[0]
        if i == j: U[lab] = v
        else: V.append((lab, scpos(A, X, j) - X[i - 1], v))
    return {"U": U, "V": V}

def write_card(C, t):    # card text for input t
    sp, nb = nbrs(t); L = ["HUBBARD {ortho-atomic}"]
    for a, lst in sorted(nb.items()):
        lab = sp[a - 1]; L.append("V %s-3d %s-3d %d %d %.4f" % (lab, lab, a, a, C["U"][lab]))
        for dd, j, vec in lst:
            m = [v for l2, b, v in C["V"] if l2 == lab and np.linalg.norm(b - vec) < 0.02]
            assert len(m) == 1, "V not mapped: %s bond %s" % (lab, vec)
            L.append("V %s-3d Cl-3p %d %d %s" % (lab, a, j, "%.4f" % m[0] if abs(m[0]) > 1e-6 else "1.0d-8"))
    return "\n".join(L) + "\n"

def put(t, card): return t[:t.index("HUBBARD")] + card
def load(p): return parse_card(rd(p), rd(TMPL))

def card0(U, outp):
    t = rd(TMPL); sp, nb = nbrs(t)
    C = {"U": {sp[a - 1]: float(U) for a in nb}, "V": [(sp[a - 1], vec, 0.0) for a, l in nb.items() for dd, j, vec in l]}
    for a, l in nb.items(): print("%s nearest Cl (A): %s" % (sp[a - 1], " ".join("%.4f" % x[0] for x in l)))
    wr(outp, write_card(C, t))

def gen(D, cardp):
    C = load(cardp)
    for o in SEEDS:
        t = rd("HP/U4.47/s_%s.in" % o).replace("pseudo_dir = '../../pseudo'", "pseudo_dir = '%s/pseudo'" % os.getcwd())
        assert "pseudo_dir = '%s/pseudo'" % os.getcwd() in t, "pseudo_dir"
        wr(os.path.join(D, "s_%s.in" % o), put(t, write_card(C, t)))

def show(C):
    return "  ".join("U(%s)=%.3f V=[%s]" % (lab, C["U"][lab], " ".join("%.3f" % v for l2, b, v in C["V"] if l2 == lab))
                     for lab in sorted(C["U"]))

def hubdat(D, fn):
    t = rd(os.path.join(D, fn)); L = [l for l in t.split("\n") if l.startswith(("HUBBARD", "V"))]
    C = parse_card("\n".join(L), rd(os.path.join(D, "s_o33.in")))
    assert len(C["U"]) == 2 and len(C["V"]) == 12, "%s: %d U, %d V" % (fn, len(C["U"]), len(C["V"]))
    return C

def diff(A, B):         # |dU| and |dV| (V matched by Fe label and bond vector)
    d = [abs(A["U"][k] - B["U"][k]) for k in A["U"]]
    for l, b, v in A["V"]:
        m = [w for l2, b2, w in B["V"] if l2 == l and np.linalg.norm(b - b2) < 0.02]; assert len(m) == 1; d.append(abs(v - m[0]))
    return d

def nxt(D, outp):
    C = hubdat(D, "HUBBARD_q1.dat"); wr(outp, write_card(C, rd(TMPL))); print(show(C))

def qcmp(D):
    A, B = hubdat(D, "HUBBARD_q1.dat"), hubdat(D, "HUBBARD_q2.dat")
    d = diff(A, B)
    t = "q-convergence (%s): q 2x2x1 %s\n                      q 2x2x2 %s\n  max |d(U,V)| = %.4f eV" % (D, show(A), show(B), max(d))
    wr("S2/UV/hp_q2_check.txt", t + "\n"); print(t)

def dU(a, b):
    A, B = load(a), load(b)
    d = diff(A, B)
    print("max |d(U,V)| = %.4f eV" % max(d)); return 0 if max(d) < TOL else 1

def flip(cardp):
    C = load(cardp); out = []
    for f in sorted(glob.glob("EG/eg_U4.47_afm_o*.in") + glob.glob("EG/eg_U4.47_fm_o*.in")):
        n0 = os.path.basename(f)[:-3]; n = n0.replace("eg_U4.47", "uv")
        t = rd(f).replace("pseudo_dir = '../pseudo'", "pseudo_dir = '%s/pseudo'" % os.getcwd())
        t = t.replace("prefix = '%s'" % n0, "prefix = '%s'" % n).replace("outdir = './tmp_%s'" % n0, "outdir = './tmp_%s'" % n)
        assert "prefix = '%s'" % n in t and "vdw_corr = 'dft-d3'" in t and "pseudo_dir = '%s/pseudo'" % os.getcwd() in t, f
        wr("S2/FLIP/%s.in" % n, put(t, write_card(C, t))); out.append(n)
    print(" ".join(out))

def vused(f):           # V actually used by pw.x (verbosity high neighbourhood table): Fe-Cl pairs incl. reverse
    v = [float(m.group(4)) for m in re.finditer(r"^\s+(\d+)\s+(\d+)\s+([\d.]+)\s+V =\s+([-\d.]+)", rd(f), re.M)
         if m.group(1) != m.group(2)]
    nz = [x for x in v if abs(x) > 1e-3]
    return "pw.x V table: %d inter-site pairs, %d nonzero, range %.3f..%.3f eV" % (len(v), len(nz), min(nz or [0]), max(nz or [0]))

def summary():
    import fecl2_eg as e, fecl2_hp as h
    P, _ = h.pref()
    L = ["# FeCl2 stage 2a: self-consistent DFT+U+V (U Fe 3d; V Fe 3d - Cl 3p, six nearest Cl per Fe), P-P AFM, hp.x q 2x2x1",
         "# reference (DFT+U, U_LR = 4.47, D3): E_flip a1g 0.7687, P-P 0.7461 meV/Fe; experiment, exchange part: 0.360 meV/Fe"]
    for f in sorted([f for f in glob.glob("S2/UV/card_*.txt") if re.search(r"card_\d+\.txt$", f)], key=lambda s: int(re.findall(r"\d+", s)[-1])):
        L.append("%-22s %s" % (f, show(load(f))))
    for f in sorted(glob.glob("S2/UV/it*/chk.txt")):
        L.append("%s: %s" % (f, rd(f).strip()))
        h2 = f.replace("chk.txt", "hpscf2.out")
        if os.path.exists(h2): L.append("    " + vused(h2))
    if os.path.exists("S2/UV/hp_q2_check.txt"): L.append(rd("S2/UV/hp_q2_check.txt").strip())
    if os.path.exists("S2/FLIP/uv_afm_o33.out"): L.append("uv_afm_o33 " + vused("S2/FLIP/uv_afm_o33.out"))
    R = {}
    for f in sorted(glob.glob("S2/FLIP/uv_*.out")):
        r = e.parse(f); n = os.path.basename(f)[:-4]
        if r["ok"]:
            k, ov, o12 = h.state(r, P); k = "PP" if k.startswith("PP") else k
            R.setdefault((k, n.split("_")[1]), []).append(r["E"])
            L.append("%-12s %-6s ov=%.3f E=%.8f" % (n, k, ov, r["E"]))
        else: L.append("%-12s NOTCONV" % n)
    for k in sorted(set(x for x, _ in R)):
        if (k, "afm") in R and (k, "fm") in R:
            L.append("E_flip(%s, U+V) = %.4f meV/Fe" % (k, (min(R[(k, "fm")]) - min(R[(k, "afm")])) / 2 * RY))
    wr("s2_ozet.txt", "\n".join(L) + "\n"); print("\n".join(L))

if __name__ == "__main__":
    a = sys.argv
    if a[1] == "card0": card0(a[2], a[3])
    elif a[1] == "gen": gen(a[2], a[3])
    elif a[1] in ("pick", "chk"):
        import fecl2_hp as h; sys.exit(h.pick(a[2]) if a[1] == "pick" else h.chk(a[2]))
    elif a[1] == "next": nxt(a[2], a[3])
    elif a[1] == "qcmp": qcmp(a[2])
    elif a[1] == "dU": sys.exit(dU(a[2], a[3]))
    elif a[1] == "flip": flip(a[2])
    elif a[1] == "sum": summary()
