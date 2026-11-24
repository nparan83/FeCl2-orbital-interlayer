# fecl2_eg.py - FeCl2 v1c: collinear C3-broken (eg-type) orbital states, interlayer energy vs U. ASCII only. Needs numpy.
# Run from the FeCl2 directory (needs fecl2_gen.py, settings.txt, fft_base.txt, pseudo/, U*.0/c111_u[du].out from v1).
#   python3 fecl2_eg.py gen                    -> EG/*.in
#   python3 fecl2_eg.py list main|fill|e90|k12 -> run names for the job script (fill = only for U still without a pair)
#   python3 fecl2_eg.py sum                    -> run table, orbital classes, E_flip per class vs a1g
# Run name: <set>_U<U>_<afm|fm>_o<i><j>[r]: minority electron starts in ns eigenvector i on Fe(layer 1), j on Fe(layer 2).
# The eg doublet is degenerate at the start, so (i,j) only seeds the SCF; the converged state is classified from the output:
#   family P = orbital of the reference run (lowest converged non-a1g AFM run at U=4) and its site-symmetry images,
#   family Q = the orthogonal partner orbitals of the same doublet; F / R = same / different orientation on the two layers.
# E_flip is formed only from an AFM and an FM run of the same class. Sets: main (U 4,3,5,6), e90 and k12 (U 4 checks).
import sys, os, re, math
import numpy as np
import fecl2_gen as g
RY = 13605.693122994   # meV
D = "EG"; ULIST = ["4.0", "3.0", "5.0", "6.0"]; MAGS = ("afm", "fm")
MUB, MSAT = 0.05788381806, 4.3   # meV/T ; saturation moment (mu_B/Fe), only for the field-equivalent column

def names(tag):
    if tag == "main": return ["eg_U%s_%s_o%s" % (U, m, o) for U in ULIST for m in MAGS for o in ("22", "23")]
    if tag in ("e90", "k12"): return ["%s_U4.0_%s_o%s" % (tag, m, o) for m in MAGS for o in ("22", "23")]
    if tag == "fill": return ["eg_U%s_%s_o%s" % (U, m, o) for U in ULIST for m in MAGS for o in ("22r", "23r", "33", "12", "11")]
    return []

def gen():
    S = g.settings(); z = float(S["z"]); kb = tuple(int(x) for x in S["kbase"].split(","))
    os.makedirs(D, exist_ok=True)
    for tag in ("main", "fill", "e90", "k12"):
        for n in names(tag):
            w = n.split("_"); U = w[1][1:]; fm = w[2] == "fm"; o = w[3][1:]; rob = o.endswith("r"); i1, i2 = int(o[0]), int(o[1])
            ecw, ecr = ("90", "1080") if tag == "e90" else (S["ecw"], S["ecr"])
            fn = os.path.join(D, n + ".in")
            g.write_input(n, (1, 1, 1), (1, -1), U, z, ecw, ecr, fn, occ=0, nosym=True,
                          kb=(12, 12, 2) if tag == "k12" else kb, maxstep=300 if rob else 200)
            t = open(fn).read()
            L = ["  starting_ns_eigenvalue(%d,%d,%d) = %s" % (m, isp, ityp, "1.0" if m == idx else "0.0")
                 for ityp, isp, idx in ((1, 2, i1), (2, 2 if fm else 1, i2)) for m in range(1, 6)]   # minority channel of each Fe
            key = "  starting_magnetization(3) = 0.0"; assert key in t
            t = t.replace(key, key + "\n" + "\n".join(L))
            if fm: assert "starting_magnetization(2) = -0.8" in t; t = t.replace("starting_magnetization(2) = -0.8", "starting_magnetization(2) = 0.8")
            t = t.replace("&ELECTRONS", "&ELECTRONS\n  startingwfc = 'atomic'" + ("\n  diagonalization = 'cg'\n  mixing_ndim = 12" if rob else ""))
            if rob: t = t.replace("mixing_beta = 0.3", "mixing_beta = 0.2")
            open(fn, "w").write(t)
    print("inputs written:", D, "z=%s ecut=%s/%s k=%s" % (S["z"], S["ecw"], S["ecr"], S["kbase"]))

def parse(fn):
    r = {"done": False, "ok": False, "E": None, "Elast": None, "TS": None, "it": 0, "atoms": []}
    if not os.path.exists(fn): return r
    t = open(fn).read()
    r["done"] = "JOB DONE" in t or "convergence NOT achieved" in t
    e = re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M); r["E"] = float(e[-1]) if e else None
    el = re.findall(r"^\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M); r["Elast"] = float(el[-1]) if el else r["E"]
    r["ok"] = "convergence has been achieved" in t and r["E"] is not None
    ts = re.findall(r"smearing contrib\. \(-TS\)\s+=\s+(-?\d+\.\d+)\s+Ry", t); r["TS"] = float(ts[-1]) if ts else None
    r["it"] = len(re.findall(r"iteration #", t))
    i = t.rfind("HUBBARD OCCUPATIONS")
    if i < 0: i = t.rfind("enter write_ns")
    if i > 0:
        for a in re.split(r"-+ ATOM\s+\d+ -+", t[i:])[1:]:
            mg = re.search(r"Atomic magnetic moment for atom\s+\d+\s+=\s+(-?\d+\.\d+)", a)
            tr = re.search(r"\(up, down, total\) =\s+(\S+)\s+(\S+)", a); sp = []
            for s in re.split(r"SPIN\s+\d", a)[1:3]:
                try:
                    ev = np.array(s.split("eigenvalues:")[1].split("eigenvectors")[0].split(), float)
                    vec = np.array(s.split("(columns):")[1].split("occupation")[0].split(), float).reshape(5, 5)
                    sp.append((ev, vec))
                except Exception: pass
            if mg and tr and len(sp) == 2:
                ev, vec = sp[1] if float(tr.group(1)) > float(tr.group(2)) else sp[0]       # minority spin channel
                o = np.argsort(ev)[::-1]; v = vec[:, o[0]].copy()
                if v[np.argmax(np.abs(v))] < 0: v = -v                                      # fix the global sign only
                r["atoms"].append({"mag": float(mg.group(1)), "n1": ev[o[0]], "n2": ev[o[1]], "v": v})
    return r

def images():
    # site group of Fe (D3d, z || c; inversion acts trivially on d): C3^k and M*C3^k, M = mirror x -> -x.
    # QE d basis z2, xz, yz, x2-y2, xy: (xz, yz) rotate with phi, (x2-y2, xy) with 2*phi.
    out = []; M = np.diag([1.0, -1.0, 1.0, 1.0, -1.0])
    for k in range(3):
        p = 2 * math.pi * k / 3; R = np.eye(5)
        for i, q in ((1, p), (3, 2 * p)):
            R[i:i+2, i:i+2] = [[math.cos(q), math.sin(q)], [-math.sin(q), math.cos(q)]]
        out += [R, M @ R]
    return out
IMG = images()

def refs(t):
    # t: reference orbital (family P). q: orthogonal partner inside the same E doublet = (C3 t - C3^2 t), normalised.
    q = IMG[2] @ t - IMG[4] @ t; nq = np.linalg.norm(q)
    return (t, q / nq if nq > 1e-6 else None)

def fam(v, T):
    b = ("?", 0.0)
    for f, ref in (("P", T[0]), ("Q", T[1])):
        if ref is None: continue
        o = max(abs(float(np.dot(v, G @ ref))) for G in IMG)
        if o > b[1]: b = (f, o)
    return b

def kind(r, T):
    # split = fractional doublet; a1g; int = integer non-a1g (no reference yet); else <fam1><fam2>-<F|R|a|b>; other = unmatched
    a = r["atoms"]
    if len(a) != 2: return "-", 0.0
    if min(x["n1"] - x["n2"] for x in a) < 0.5: return "split", 0.0
    if min(x["v"][0]**2 for x in a) > 0.8: return "a1g", 0.0
    if T is None: return "int", 0.0
    f1, f2 = fam(a[0]["v"], T), fam(a[1]["v"], T); ov = min(f1[1], f2[1])
    if ov < 0.97: return "other", ov
    o12 = abs(float(np.dot(a[0]["v"], a[1]["v"])))
    if f1[0] == f2[0]: return f1[0] + f2[0] + ("-F" if o12 >= 0.97 else "-R"), ov     # same / C3-rotated orientation (0.5)
    return "PQ" + ("-a" if o12 < 0.4 else "-b"), ov                                     # orthogonal (0) / 30 deg (0.87)

def load():
    R = {}
    for tag in ("main", "fill", "e90", "k12"):
        for n in names(tag):
            r = parse(os.path.join(D, n + ".out"))
            if r["it"] > 0 or r["done"]: R[n] = r
    c = [(r["E"], n) for n, r in R.items() if n.startswith("eg_U4.0_afm") and r["ok"] and kind(r, None)[0] == "int"]
    return R, (refs(R[min(c)[1]]["atoms"][0]["v"]) if c else None), (min(c)[1] if c else None)

def classes(R, T, tag, U):
    # {class: {mag: (E, name)}} lowest converged run per class and magnetic order
    out = {}
    for n, r in R.items():
        w = n.split("_")
        if w[0] != tag or w[1] != "U" + U or not r["ok"]: continue
        k = kind(r, T)[0]
        if k in ("-", "split", "a1g", "int", "other"): continue
        d = out.setdefault(k, {})
        if w[2] not in d or r["E"] < d[w[2]][0]: d[w[2]] = (r["E"], n)
    return out

def need(R, T):
    out = []
    for U in ULIST:
        if T is None or not any(len(d) == 2 for d in classes(R, T, "eg", U).values()):
            out += [n for n in names("fill") if n.split("_")[1] == "U" + U]
    return out

def summary():
    R, T, tn = load()
    print("== runs (v = minority-spin occupied orbital, QE d basis: z2, xz, yz, x2-y2, xy; z || c)")
    print("%-22s %-4s %4s %16s %8s %6s %6s %-6s %5s  v(Fe1) | v(Fe2)" % ("name", "conv", "it", "E or E_last (Ry)", "-TS", "m1", "m2", "class", "ov"))
    for n in sorted(R):
        r = R[n]; k, ov = kind(r, T); a = r["atoms"]
        vs = " | ".join(" ".join("%6.3f" % x for x in y["v"]) for y in a) if a else "-"
        print("%-22s %-4s %4d %16.8f %8.1e %6.2f %6.2f %-6s %5.3f  %s" % (n, "yes" if r["ok"] else "NO", r["it"],
              r["E"] if r["ok"] else (r["Elast"] or 0.0), r["TS"] if r["TS"] is not None else 0.0,
              a[0]["mag"] if a else 0.0, a[1]["mag"] if len(a) > 1 else 0.0, k, ov, vs))
    if T is None: print("### REFERANS YOK: U=4 AFM icin yakinsamis, tamsayi dolu, a1g olmayan kosu yok"); print("== still missing:", " ".join(ULIST)); return
    print("== reference orbital P from %s : %s" % (tn, " ".join("%6.3f" % x for x in T[0])))
    print("== partner orbital   Q                        : %s" % (" ".join("%6.3f" % x for x in T[1]) if T[1] is not None else "-"))
    print("== interlayer energy per class: E_flip = [E(FM) - E(AFM)]/2 Fe (meV/Fe); dE = E_AFM(class) - E_AFM(a1g) (meV/Fe)")
    print("%-4s %-4s %-6s %10s %10s %10s %12s  %s" % ("set", "U", "class", "Eflip", "Eflip(a1g)", "dE", "Hc_eq (kOe)", "runs used / missing"))
    for tag, Us in (("eg", sorted(ULIST)), ("e90", ["4.0"]), ("k12", ["4.0"])):
        for U in Us:
            ra, rf = parse("U%s/c111_ud.out" % U), parse("U%s/c111_uu.out" % U)
            fa = "%.4f" % ((rf["E"] - ra["E"]) / 2 * RY) if (ra["ok"] and rf["ok"]) else "-"
            C = classes(R, T, tag, U)
            if not C: print("%-4s %-4s %-6s  eslesen yakinsamis kosu yok" % (tag, U, "-"))
            for k in sorted(C, key=lambda k: min(x[0] for x in C[k].values())):
                d = C[k]
                de = "%.2f" % ((d["afm"][0] - ra["E"]) / 2 * RY) if ("afm" in d and ra["ok"] and tag == "eg") else "-"
                if len(d) == 2:
                    ef = (d["fm"][0] - d["afm"][0]) / 2 * RY
                    print("%-4s %-4s %-6s %10.4f %10s %10s %12.2f  %s %s" % (tag, U, k, ef, fa, de, ef / (MSAT * MUB) * 10, d["afm"][1], d["fm"][1]))
                else:
                    print("%-4s %-4s %-6s %10s %10s %10s %12s  only %s (%s)" % (tag, U, k, "-", fa, de, "-", list(d)[0], list(d.values())[0][1]))
    print("== consistency: converged runs of the same (set, U, mag, class) must agree (max spread, meV/Fe)")
    G = {}
    for n, r in R.items():
        if r["ok"]: G.setdefault((n.rsplit("_", 1)[0], kind(r, T)[0]), []).append(r["E"])
    for key in sorted(G):
        if len(G[key]) > 1: print("  %-18s %-6s n=%d spread=%.4f" % (key[0], key[1], len(G[key]), (max(G[key]) - min(G[key])) / 2 * RY))
    print("== U without a matched AFM/FM pair after this pass:", " ".join(sorted(set(n.split("_")[1][1:] for n in need(R, T)))) or "none")

if __name__ == "__main__":
    md = sys.argv[1]
    if md == "gen": gen()
    elif md == "sum": summary()
    elif md == "list":
        if sys.argv[2] == "fill": R, T, _ = load(); print(" ".join(need(R, T)))
        else: print(" ".join(names(sys.argv[2])))
