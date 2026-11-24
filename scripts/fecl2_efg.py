# fecl2_efg.py v1.1 - FeCl2: 57Fe electric field gradient (EFG) of the collinear DFT+U orbital solutions with QE-GIPAW (job='efg').
# Adapted from FeF2 fef2_efg.py v2.2 (TRUBA, 17.11.2026: self-built QE 7.2 pw.x + QE-GIPAW 7.2; GIPAW PAW files by ld1.x).
# Solutions per U (6-atom AFM cell, production settings; v1/v1c/v1d inputs unchanged except pseudo_dir, outdir, prefix):
#   a1g = U<U>/c111_ud (symmetric, occ = 1); P/Q classes = lowest-energy converged AFM run of each fecl2_eg class
#   (PP-F, PP-R, QQ-F, QQ-R, PQ-a, PQ-b; kind2: family threshold 0.95) in EG/. Checks: converged, same class, dE(rerun - prod).
# gipaw.x job='efg' -> per Fe: Vzz (Ha/bohr^2), axis, eta (Q(57Fe*) = 0.16 b); full tensor -> V_cc (c = Cartesian z) and
#   the angle between the Vzz axis and c. dE_Q = (eQ Vzz / 2h) sqrt(1 + eta^2/3), signed with Vzz; 1 mm/s = 11.6248 MHz.
# Cleanup: after gipaw.x succeeds, only the wavefunction files of that run; XML, charge density, inputs, logs are kept.
# Usage (from FeCl2/efg/, ROOT = FeCl2/):  python3 fecl2_efg.py prep | run U | sum     (U as in the run names: 4.47, 4.0 ...)
# Measurement: Ono, Ito, Fujita, JPSJ 19, 2119 (1964): powder dE_Q 1.36(3) mm/s at 4.2 K, 0.80(2) at 290 K; single crystal
#   (room temperature, gamma beam along c): e2qQ > 0 with the principal axis taken along c; no hyperfine field below T_N.
# ASCII only. numpy only.
import sys, os, re, glob, shutil, subprocess, html
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
RY = 13605.693122994; AU_VM2 = 9.7173624292e21; MHZ_AU = 37.594; MMS = 11.6248; Q_FE = 16.0
PSF = ["Fe.pbe-spn-kjpaw_psl.0.2.1", "Cl.pbe-n-kjpaw_psl.0.3.0"]
PG = os.path.join(HERE, "pseudo_gipaw")
sys.path.insert(0, ROOT); os.chdir(ROOT)
import fecl2_eg as e

def sh(d, cmd):
    pre = "MPIRUN=${MPIRUN:-mpirun}; NK=${NK:-8}; cd %s && " % d
    return subprocess.run(["bash", "-c", pre + cmd], check=False).returncode

def ld1input(upf, name):
    # ld1.x input stored in the production UPF (<PP_INPUTFILE>; '&' may be '@' or '&amp;') + GIPAW reconstruction flags
    t = open(upf).read(); m = re.search(r"<PP_INPUTFILE>(.*?)</PP_INPUTFILE>", t, re.S)
    if not m: return None
    s = "\n".join(re.sub(r"^\s*@", "&", l) for l in html.unescape(m.group(1)).strip("\n").splitlines()) + "\n"
    if not re.search(r"(?im)^\s*&input\s*$", s): s = "&input\n" + s.lstrip()
    s = re.sub(r"file_pseudopw\s*=\s*'[^']*'", "file_pseudopw='%s.UPF'" % name, s)
    s = re.sub(r"(?im)^\s*(lgipaw_reconstruction|use_paw_as_gipaw)\s*=.*\n", "", s)
    s2 = re.sub(r"(?im)^(\s*&inputp\s*\n)", r"\1lgipaw_reconstruction=.true.,\nuse_paw_as_gipaw=.true.,\n", s, count=1)
    return s2 if s2 != s else None

def flags(f):
    h = open(f).read(6000); g = re.search(r'has_gipaw="(\w+)"', h); v = re.search(r"Dal Corso\s+v\.(\S+)", h)
    return (g.group(1) if g else "?"), (v.group(1) if v else "?")

def prep():
    os.makedirs(PG, exist_ok=True); ld1 = shutil.which("ld1.x")
    for p in PSF:
        prod = os.path.join(ROOT, "pseudo", p + ".UPF"); dst = os.path.join(PG, p + ".UPF"); hg, ver = flags(prod)
        if hg.lower().startswith("t"):
            shutil.copy(prod, dst); how = "production UPF (has GIPAW data)"
        else:
            inp = ld1input(prod, p) if ld1 else None
            if inp is None: print("### %s: no ld1.x or no usable PP_INPUTFILE" % p); sys.exit(1)
            open(os.path.join(PG, p + "_gipaw.in"), "w").write(inp)
            if os.path.exists(dst): os.remove(dst)
            sh(PG, "ld1.x < %s_gipaw.in > %s.ld1.out 2>&1" % (p, p)); how = "ld1.x from production PP_INPUTFILE"
            if not os.path.exists(dst): print("### ld1.x failed: %s (efg/pseudo_gipaw/%s.ld1.out)" % (p, p)); sys.exit(1)
        g2, v2 = flags(dst)
        print("%-28s production: has_gipaw %s, ld1 v.%s -> %s: has_gipaw %s, ld1 v.%s" % (p, hg, ver, how, g2, v2))
        if not g2.lower().startswith("t"): print("### no GIPAW data in %s" % p); sys.exit(1)

def kind2(r, T, thr=0.95):
    # as fecl2_eg.kind, but family threshold 0.95: the Q partner carries 4.7-6.9 % z2 and overlaps its z2-free reference by
    # only ~0.97 (draft Sec. 3.1: the class is fixed by the larger of the two family overlaps; P itself overlaps 1.000)
    a = r["atoms"]
    if len(a) != 2: return "-"
    if min(x["n1"] - x["n2"] for x in a) < 0.5: return "split"
    if min(x["v"][0] ** 2 for x in a) > 0.8: return "a1g"
    f = [e.fam(x["v"], T) for x in a]
    if min(y[1] for y in f) < thr: return "other"
    o12 = abs(float(np.dot(a[0]["v"], a[1]["v"])))
    if f[0][0] == f[1][0]: return f[0][0] * 2 + ("-F" if o12 >= 0.97 else "-R")
    return "PQ" + ("-a" if o12 < 0.4 else "-b")

def sols(U):
    e.ULIST = list(dict.fromkeys(["4.0", "3.0", "5.0", "6.0", U]))
    R, T, tn = e.load(); out = []
    a = e.parse("U%s/c111_ud.out" % U)
    if a["ok"] and kind2(a, T) == "a1g": out.append(("a1g", "U%s/c111_ud" % U, a["E"]))
    C = {}
    for n, r in R.items():
        w = n.split("_")
        if w[0] != "eg" or w[1] != "U" + U or w[2] != "afm" or not r["ok"]: continue
        k = kind2(r, T)
        if k in ("-", "split", "a1g", "other"): continue
        if k not in C or r["E"] < C[k][0]: C[k] = (r["E"], n)
    for k in sorted(C, key=lambda k: C[k][0]): out.append((k, "EG/" + C[k][1], C[k][0]))
    return out, T

def species(t):
    sp = []
    for l in t[t.index("ATOMIC_SPECIES"):].splitlines()[1:]:
        w = l.split()
        if len(w) < 3 or not w[2].upper().endswith(".UPF"): break
        sp.append(w[0])
    return sp

def run(U):
    d = os.path.join(HERE, "U" + U); os.makedirs(d, exist_ok=True); S, T = sols(U)
    if not S: print("### no converged solutions for U = %s" % U); sys.exit(1)
    for cls, src, E0 in S:
        n = cls.replace("-", ""); t = open(src + ".in").read()
        t = re.sub(r"pseudo_dir\s*=\s*'[^']*'", "pseudo_dir = '%s'" % PG, t)
        t = re.sub(r"outdir\s*=\s*'[^']*'", "outdir = './tmp_%s/'" % n, t)
        t = re.sub(r"prefix\s*=\s*'[^']*'", "prefix = 'efg_%s'" % n, t)
        open(os.path.join(d, n + ".in"), "w").write(t); po = os.path.join(d, n + ".out"); go = os.path.join(d, "g_%s.out" % n)
        open(os.path.join(d, n + ".src"), "w").write("%s %s %.10f\n" % (cls, src, E0))
        if go and os.path.exists(go) and "NQR/NMR SPECTROSCOPIC PARAMETERS" in open(go).read(): print("done   %s" % n); continue
        if not (os.path.exists(po) and "JOB DONE" in open(po).read()):
            print("pw     %s <- %s" % (n, src), flush=True); sh(d, "$MPIRUN pw.x -nk $NK -in %s.in > %s.out 2>&1" % (n, n))
        r = e.parse(po); k2 = kind2(r, T) if r["ok"] else "NOTCONV"
        print("class  %s: production %s, rerun %s, dE(rerun-prod) %s ueV/cell" % (n, cls, k2,
              "%+.2f" % ((r["E"] - E0) * RY * 1e3) if r["ok"] else "-"), flush=True)
        if not r["ok"]: print("EFG_FAIL %s (pw.x not converged; tmp kept)" % n); continue
        if os.environ.get("EFG_NOGIPAW"): continue                                   # local code-path test only
        q = ["  Q_efg(%d) = %.1f" % (i + 1, Q_FE if s.startswith("Fe") else 0.0) for i, s in enumerate(species(t))]
        open(os.path.join(d, "g_%s.in" % n), "w").write("&inputgipaw\n  job = 'efg'\n  prefix = 'efg_%s'\n  tmp_dir = './tmp_%s/'\n"
                                                         "  verbosity = 'high'\n%s\n/\n" % (n, n, "\n".join(q)))
        rc = sh(d, "$MPIRUN gipaw.x -nk $NK -in g_%s.in > g_%s.out 2>&1" % (n, n))
        ok = os.path.exists(go) and "NQR/NMR SPECTROSCOPIC PARAMETERS" in open(go).read()
        print("%s %s (rc %d)" % ("efg ok  " if ok else "EFG_FAIL", n, rc), flush=True)
        if ok: sh(d, "rm -f tmp_%s/*.wfc* tmp_%s/*.save/wfc*.dat tmp_%s/*.save/wfc*.hdf5" % (n, n, n))
        elif cls == S[0][0]: print("### EFG_FAIL on the first solution - stop (tmp kept)"); sys.exit(1)

def wall(t):
    m = re.findall(r"(?:PWSCF|GIPAW)\s*:.*CPU\s+(.*?)\s*WALL", t); s = 0.0
    if m:
        for x, uu in re.findall(r"([\d.]+)\s*([dhms])", m[-1]): s += float(x) * {"d": 86400, "h": 3600, "m": 60, "s": 1}[uu]
    return s

def gparse(fn):
    t = open(fn).read(); out = {}
    for lab, na, vzz, ax in re.findall(r"^\s+(\S+)\s+(\d+)\s+Vzz=\s+(\S+)\s+axis=\(\s*(\S+\s+\S+\s+\S+)\)", t, re.M):
        out[int(na)] = {"lab": lab, "Vzz": float(vzz), "axis": np.array(ax.split(), float)}
    for lab, na, cq, eta in re.findall(r"^\s+(\S+)\s+(\d+)\s+Q=\s+\S+\s+1e-30 m\^2\s+Cq=\s+(\S+) MHz\s+eta=\s+(\S+)", t, re.M):
        out[int(na)].update(Cq=float(cq), eta=float(eta))
    if "total EFG (symmetrized)" in t:                                               # full tensor (as efg_frame.py, FeF2)
        b = t.split("total EFG (symmetrized)")[1].splitlines()[:80]
        for na in out:
            rows = [l.split()[2:5] for l in b if re.match(r"\s+\S+\s+%d\s+-?\d" % na, l)][:3]
            if len(rows) == 3: out[na]["V"] = np.array(rows, float)
    return out, wall(t)

def summary():
    L = []; P = lambda s: L.append(s); tot = 0.0
    P("# fecl2_efg sum. 57Fe EFG per collinear DFT+U solution (6-atom AFM cell, z || c). Q(57Fe*) = 0.16 b. Vzz, V_cc in Ha/bohr^2;")
    P("# 1 Ha/bohr^2 = 9.717e21 V/m^2. dE_Q = (eQVzz/2h) sqrt(1+eta^2/3) signed with Vzz (mm/s). ang = angle(Vzz axis, c).")
    P("# Measurement (Ono 1964): dE_Q 1.36(3) mm/s at 4.2 K, 0.80(2) at 290 K; e2qQ > 0, principal axis taken along c.")
    for d in sorted(glob.glob(os.path.join(HERE, "U*"))):
        U = os.path.basename(d)[1:]; rows = []
        for sf in glob.glob(os.path.join(d, "*.src")):
            cls, src, E0 = open(sf).read().split(); n = cls.replace("-", ""); rows.append((float(E0), cls, n))
        if not rows: continue
        ea = [E0 for E0, c, n in rows if c == "a1g"]; ref = ea[0] if ea else min(rows)[0]
        P("\n== U %s  (E - E(%s) from the production outputs)" % (U, "a1g" if ea else "lowest"))
        P("   class  E-Eref(meV/Fe)  rerun class  dE(rerun-prod)  Fe   Vzz(a.u.)  Vzz(1e21)   eta    axis                    ang(deg)  V_cc(a.u.)  dE_Q(mm/s)")
        for E0, cls, n in sorted(rows):
            go = os.path.join(d, "g_%s.out" % n); po = os.path.join(d, n + ".out")
            r = e.parse(po) if os.path.exists(po) else {"ok": False}
            k2 = "-" if not r["ok"] else kind2(r, sols_T(U))
            dE = "%+8.2f ueV" % ((r["E"] - E0) * RY * 1e3) if r["ok"] else "     -     "
            if os.path.exists(po): tot += wall(open(po).read())
            if not os.path.exists(go): P("   %-6s %10.2f      %-10s %s   (no EFG)" % (cls, (E0 - ref) / 2 * RY, k2, dE)); continue
            g, wg = gparse(go); tot += wg; fe = [na for na in sorted(g) if g[na]["lab"].startswith("Fe")]
            for j, na in enumerate(fe):
                x = g[na]; eta = x.get("eta", float("nan")); dq = MHZ_AU * x["Vzz"] / 2 * np.sqrt(1 + eta ** 2 / 3) / MMS
                ang = np.degrees(np.arccos(min(1.0, abs(x["axis"][2]) / np.linalg.norm(x["axis"]))))
                vcc = "%+9.4f" % x["V"][2, 2] if "V" in x else "    -    "
                head = "   %-6s %10.2f      %-10s %s  " % (cls, (E0 - ref) / 2 * RY, k2, dE) if j == 0 else " " * 52
                P("%s %-4s %+9.4f  %+8.2f   %5.3f  (%6.3f %6.3f %6.3f)  %6.1f    %s   %+7.3f" % (head, x["lab"], x["Vzz"], x["Vzz"] * AU_VM2 / 1e21,
                  eta, *x["axis"], ang, vcc, dq))
    P("\n== cost: WALL of pw.x + gipaw.x outputs = %.2f node-h = %.1f core-h (56 cores)" % (tot / 3600, tot / 3600 * 56))
    s = "\n".join(L); print(s); open(os.path.join(HERE, "efg_sum.txt"), "w").write(s + "\n")

_T = {}
def sols_T(U):
    if U not in _T: _T[U] = sols(U)[1]
    return _T[U]

if __name__ == "__main__":
    if sys.argv[1] == "prep": prep()
    elif sys.argv[1] == "run": run(sys.argv[2])
    elif sys.argv[1] == "sum": summary()
    elif sys.argv[1] == "list":
        for c, s, E0 in sols(sys.argv[2])[0]: print(c, s, "%.8f" % E0)
