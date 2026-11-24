# fecl2_decide.py - step-0 parser and automatic decisions for the FeCl2 chain. ASCII only. Needs numpy.
# Usage (from the FeCl2 directory): python3 fecl2_decide.py relax|orb|conv|chk   -> updates settings.txt
# Every decision is printed with its numbers; S0_ozet.txt = the summary to paste into the chat.
import sys, os, re, math, glob
import numpy as np
RY = 13605.693122994   # meV
D = "S0"

def parse(fn):
    r = {"ok": False, "E": None, "Elast": None, "TS": None, "atoms": [], "nat": None, "fft": [None, None]}
    if not os.path.exists(fn): return r
    t = open(fn).read()
    e = re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)
    r["E"] = float(e[-1]) if e else None
    el = re.findall(r"^\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M); r["Elast"] = float(el[-1]) if el else r["E"]
    r["ok"] = "JOB DONE" in t and "convergence has been achieved" in t and r["E"] is not None
    ts = re.findall(r"smearing contrib\. \(-TS\)\s+=\s+(-?\d+\.\d+)\s+Ry", t); r["TS"] = float(ts[-1]) if ts else None
    m = re.search(r"number of atoms/cell\s+=\s+(\d+)", t); r["nat"] = int(m.group(1)) if m else None
    r["fft"] = [re.search(k + r" grid:.*FFT dimensions: \(\s*(\d+),\s*(\d+),\s*(\d+)\)", t) for k in ("Dense ", "Smooth")]
    i = t.rfind("HUBBARD OCCUPATIONS")
    if i > 0:
        for a in re.split(r"-+ ATOM\s+\d+ -+", t[i:])[1:]:
            mg = re.search(r"Atomic magnetic moment for atom\s+\d+\s+=\s+(-?\d+\.\d+)", a)
            tr = re.search(r"\(up, down, total\) =\s+(\S+)\s+(\S+)", a); sp = []
            for s in re.split(r"SPIN\s+\d", a)[1:3]:
                ev = np.array(s.split("eigenvalues:")[1].split("eigenvectors")[0].split(), float)
                vec = np.array(s.split("(columns):")[1].split("occupation")[0].split(), float).reshape(5, 5)
                sp.append((ev, vec))
            if tr and len(sp) == 0 and "eigenvalues:" in a:        # noncollinear (SOC): 10x10 ns, real parts printed
                ev = np.array(a.split("eigenvalues:")[1].split("eigenvectors")[0].split(), float)
                vec = np.array(a.split("(columns):")[1].split("occupations")[0].split()[:100], float).reshape(10, 10)
                mb = slice(5, 10) if float(tr.group(1)) > float(tr.group(2)) else slice(0, 5)
                occ = [k for k in range(10) if ev[k] > 0.5]
                k = max(occ, key=lambda k: np.sum(vec[mb, k]**2)) if occ else int(np.argmax(ev))
                w = vec[mb, k]; nw = np.sum(w**2) or 1.0
                r["atoms"].append({"mag": float(tr.group(1)) - float(tr.group(2)), "occ1": ev[k], "occ2": 0.0,
                                   "vec": np.abs(w) / math.sqrt(nw), "dz2": w[0]**2 / nw})
            if mg and tr and len(sp) == 2:
                ev, vec = sp[1] if float(tr.group(1)) > float(tr.group(2)) else sp[0]      # minority channel
                o = np.argsort(ev)[::-1]
                r["atoms"].append({"mag": float(mg.group(1)), "occ1": ev[o[0]], "occ2": ev[o[1]],
                                   "vec": np.abs(vec[:, o[0]]), "dz2": vec[0, o[0]]**2})
    return r

def P(n): return parse(os.path.join(D, n + ".out"))

def label(r):
    if not r["atoms"]: return "-"
    a = r["atoms"][0]
    if a["occ1"] - a["occ2"] < 0.2: return "split(%.2f/%.2f)" % (a["occ1"], a["occ2"])   # fractional, symmetric
    return "a1g" if a["dz2"] > 0.8 else "eg-type"

def setv(**kw):
    s = {}
    if os.path.exists("settings.txt"):
        for l in open("settings.txt"):
            if "=" in l: k, v = l.strip().split("=", 1); s[k] = v
    s.update({k: str(v) for k, v in kw.items()})
    open("settings.txt", "w").write("".join("%s=%s\n" % kv for kv in s.items()))

def zfrom(n):
    fo, fi = os.path.join(D, n + ".out"), os.path.join(D, n + ".in")
    if not os.path.exists(fo): return None
    t = open(fo).read()
    if "End of BFGS Geometry Optimization" not in t: return None
    blk = t.split("Begin final coordinates")[1].split("End final coordinates")[0]
    ti = open(fi).read(); i0 = ti.index("CELL_PARAMETERS")
    cell = np.array([l.split() for l in ti[i0:].splitlines()[1:4]], float)
    for l in blk.splitlines():
        w = l.split()
        if len(w) >= 4 and w[0] == "Cl":
            f = np.array(w[1:4], float)
            for n in np.ndindex(3, 3, 3):
                c = (f + np.array(n) - 1) @ cell
                if math.hypot(c[0], c[1]) < 0.01 and 0 < c[2] < 17.536 / 2: return c[2] / 17.536
    return None

def de(a, b, na, nb):      # (E_b/nb - E_a/na) in meV per Fe; na, nb = number of Fe
    return None if (a["E"] is None or b["E"] is None or not a["ok"] or not b["ok"]) else (b["E"]/nb - a["E"]/na) * RY

mode = sys.argv[1]
if mode == "relax":
    z3, z0 = zfrom("relax_d3"), zfrom("relax_nod3")
    print("Cl z (hex): exp 0.2543 (Wilkinson 1959) | relax PBE+U+D3 %s | relax PBE+U %s" % (z3, z0))
    if z3 is None: print("### RELAX_D3 BITMEDI"); sys.exit(1)
    setv(z="%.5f" % z3, z_nod3=("%.5f" % z0) if z0 else "-")
elif mode == "orb":         # production state is chosen among SYMMETRIC runs; nosym runs are a probe only
    rows = []
    for k in range(6):
        a, f = P("orb%d_afm" % k), P("orb%d_fm" % k); d = de(a, f, 2, 2); rows.append((k, a, f, d))
        print("orb%d sym%s E_AFM %s  FM-AFM %s meV/Fe  AFM:%-16s FM:%-16s m=%s TS=%s" % (
            k, "/kontrolsuz" if k == 0 else "/occ=%d     " % k, "%.6f" % a["E"] if a["ok"] else "NOTCONV    ",
            "%7.3f" % d if d is not None else "   -   ", label(a), label(f),
            "%.2f" % a["atoms"][0]["mag"] if a["atoms"] else "-", "%.1e" % a["TS"] if a["TS"] is not None else "-"))
    ok = [x for x in rows if x[1]["ok"] and x[1]["atoms"] and x[2]["ok"]]
    if not ok: print("### ORBITAL TARAMASI BASARISIZ (yakinsayan simetrik AFM+FM cifti yok)"); sys.exit(1)
    emin = min(x[1]["E"] for x in ok)
    near = [x for x in ok if (x[1]["E"] - emin) / 2 * RY < 0.1]
    rank = lambda x: {"a1g": 0, "eg-type": 1}.get(label(x[1]), 2 if x[0] == 0 else 3)
    k, a, f, d = sorted(near, key=rank)[0]
    print("SECIM: orb%d (%s), occ=%d nosym=0 ; E - Emin = %.3f meV/Fe" % (k, label(a), k, (a["E"] - emin) / 2 * RY))
    if label(a).startswith("split"): print("### UYARI: secilen durum kesirli (split) - metal benzeri, yakinsama zor")
    if f["atoms"] and float(np.dot(a["atoms"][0]["vec"], f["atoms"][0]["vec"])) < 0.95:
        print("### UYARI: secilen durumda FM ve AFM azinlik yorungesi farkli (ortusme < 0.95)")
    for kk in range(1, 6):    # nosym probe: energy of last iteration even if not converged
        r = P("orb%dn_afm" % kk)
        if r["Elast"] is None: continue
        print("  nosym probe occ=%d: %s  E-E_secilen = %8.2f meV/Fe  %s" % (kk, "conv" if r["ok"] else "YAKINSAMADI",
              (r["Elast"] - a["E"]) / 2 * RY, label(r)))
    setv(occ=k, nosym=0)
elif mode == "conv":       # tolerance: interlayer FM-AFM within 0.005 meV/Fe of the densest setting
    R = {tg: de(P("cv_%s_afm" % tg), P("cv_%s_fm" % tg), 2, 2) for tg in ("e70", "e90", "e110", "k6", "k18")}; R["k12"] = R["e90"]
    for tg in ("e70", "e90", "e110", "k6", "k12", "k18"): print("%-5s FM-AFM %s meV/Fe" % (tg, "%9.4f" % R[tg] if R[tg] is not None else "    -"))
    if R["e90"] is None: print("### TABAN HESAPLAR (e90) YAKINSAMADI"); sys.exit(1)
    good = lambda a, b: R[a] is not None and R[b] is not None and abs(R[a] - R[b]) < 0.005
    ecw = next((e for e in ("70", "90") if good("e" + e, "e110")), "110") if R["e110"] is not None else "90"
    kb = next((k for k in ("k6", "k12") if good(k, "k18")), "k18") if R["k18"] is not None else "k12"
    kbv = {"k6": "6,6,2", "k12": "12,12,2", "k18": "18,18,4"}[kb]
    dn, sm = parse(os.path.join(D, "cv_e%s_afm.out" % ecw))["fft"]; sm = sm or dn
    open("fft_base.txt", "w").write("%s %d %s %s %s %s %s %s\n" % (ecw, int(ecw)*12, *dn.groups(), *sm.groups()))
    print("SECIM: ecutwfc/ecutrho = %s/%d Ry, k(taban) = %s ; FFT taban %s" % (ecw, int(ecw)*12, kbv, open("fft_base.txt").read().strip()))
    setv(ecw=ecw, ecr=int(ecw)*12, kbase=kbv)
elif mode == "chk":
    S = {l.split("=")[0]: l.strip().split("=")[1] for l in open("settings.txt") if "=" in l}
    a1, f1, a4, f4 = P("chk111_afm"), P("chk111_fm"), P("chk112_afm"), P("chk112_fm")
    c1, c2 = de(a1, a4, 2, 4), de(f1, f4, 2, 4)
    print("ayar: z=%s occ=%s nosym=%s ecut=%s/%s k=%s" % (S["z"], S["occ"], S["nosym"], S["ecw"], S["ecr"], S["kbase"]))
    print("olcusebilir hucre (1x1x2 - 1x1x1, meV/Fe, ~0 olmali): AFM %s  FM %s" % (c1, c2))
    print("FM-AFM meV/Fe: z_relax %s | z_exp 0.2543 %s" % (de(a1, f1, 2, 2), de(P("zexp_afm"), P("zexp_fm"), 2, 2)))
    dz = [x["dz2"] for n in ("chk111_afm", "chk111_fm", "chk112_afm", "chk112_fm") for x in P(n)["atoms"]]
    print("min dz2 agirligi (a1g ise ~1): %s" % ("%.4f" % min(dz) if dz else "-"))
    if c1 is not None and c2 is not None and max(abs(c1), abs(c2)) > 0.005: print("### UYARI: olcusebilirlik farki > 0.005 meV/Fe")
    if c1 is None or c2 is None or abs(c1) > 0.02 or abs(c2) > 0.02: print("### S0 KONTROL BASARISIZ"); sys.exit(1)
    print("### S0 KONTROL OK")
elif mode == "diag":      # C3-broken configs: does the chosen orbital survive? (no-SOC intralayer mapping viability)
    for n in ("c211_uuud", "c211_uudd", "c311_uuuuud"):
        r = P(n); t = open(os.path.join(D, n + ".out")).read() if os.path.exists(os.path.join(D, n + ".out")) else ""
        el = [float(x) for x in re.findall(r"^\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)]
        dz = [x["dz2"] for x in r["atoms"]]
        print("%-12s %s iter=%d  min dz2=%s  E(son)-E(iter 50)=%s meV/hucre" % (n, "conv" if r["ok"] else "YAKINSAMADI", len(el),
              "%.3f" % min(dz) if dz else "-", "%.2f" % ((el[-1] - el[49]) * RY) if len(el) > 50 else "-"))
elif mode == "soc":
    a, f, x, c = P("soc_afm_z"), P("soc_fm_z"), P("soc_afm_x"), P("soc_c211_uuud_z")
    for n, r in (("soc_afm_z", a), ("soc_fm_z", f), ("soc_afm_x", x), ("soc_c211_uuud_z", c)):
        print("%-16s %s E=%s" % (n, "conv" if r["ok"] else "YAKINSAMADI", r["E"] if r["ok"] else r["Elast"]))
    print("SOC: FM-AFM (z) %s meV/Fe ; E(AFM,x) - E(AFM,z) %s meV/Fe (>0: c kolay eksen)" % (de(a, f, 2, 2), de(a, x, 2, 2)))
    print("SOC k18: FM-AFM (z) %s meV/Fe ; min dz2 (SOC, eg-tipi ise ~0): %s" % (de(P("soc_afm_zk"), P("soc_fm_zk"), 2, 2),
          ["%.3f" % y["dz2"] for r in (a, f, x, c) for y in r["atoms"]]))
elif mode == "inter":     # layer-uniform set per U: E = E0 + cJp1*X + cJpp1*Jpp, X = Jp1+Jp2+2*Jp3 (all J*S^2)
    print("U    model   E_flip=E(FM)-E(AFM)[meV/Fe]  6X     Jpp1*S^2  rms    min_dz2  Hc_eq(4.3 muB)[kOe]")
    for d in sorted(glob.glob("U*.0")):
        L = [l.split() for l in open(os.path.join(d, "configs.dat")) if not l.startswith("#")]
        for pre, lab in (("", "kolineer"), ("soc_", "SOC(z)")):
            R = {w[0]: parse(os.path.join(d, pre + w[0] + ".out")) for w in L}
            ok = [w for w in L if R[w[0]]["ok"]]
            if len(ok) < 4: print("%-4s %-8s eksik/yakinsamayan: %s" % (d[1:], lab, [w[0] for w in L if not R[w[0]]["ok"]])); continue
            M = np.array([[1.0, float(w[5]), float(w[8])] for w in ok]); E = np.array([R[w[0]]["E"] / int(w[1]) * RY for w in ok])
            p = np.linalg.lstsq(M, E, rcond=None)[0]; rms = math.sqrt(np.mean((E - M @ p)**2))
            dz = min(x["dz2"] for w in ok for x in R[w[0]]["atoms"]) if all(R[w[0]]["atoms"] for w in ok) else float("nan")
            ef = (R["c111_uu"]["E"] - R["c111_ud"]["E"]) / 2 * RY
            print("%-4s %-8s %12.4f %12.4f %9.4f %7.4f %7.4f %10.2f" % (d[1:], lab, ef, 6 * p[1], p[2], rms, dz, ef / (4.3 * 0.05788381806) * 10))
