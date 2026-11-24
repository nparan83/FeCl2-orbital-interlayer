# fecl2_fit.py - FeCl2 production: parse, QC, least-squares exchange fit. ASCII only. Needs numpy.
# Convention: E = E0 + sum_bonds J_n S_i.S_j, J>0 AFM (same as FeF2 package). Collinear mapping gives J_n*S^2 (meV).
# Usage: python3 fecl2_fit.py U4.0 [U3.0 ...]  -> fecl2_J.dat, fecl2_qc.dat (+ printed table)
import sys, os, re, math
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fecl2_decide.py")).read().split("\nmode = sys.argv[1]")[0])
SETS = {"B_J123+Jp123": ["J1", "J2", "J3", "Jp1", "Jp2", "Jp3"],
        "C_B+Jpp1": ["J1", "J2", "J3", "Jp1", "Jp2", "Jp3", "Jpp1"],
        "A_J123+Jp1": ["J1", "J2", "J3", "Jp1"]}
Z = {"J1": 6, "J2": 6, "J3": 6, "Jp1": 6, "Jp2": 6, "Jp3": 12, "Jpp1": 6}   # neighbours per Fe in each shell
rows, qc = [], []
for d in sys.argv[1:]:
    U = d.rstrip("/").split("U")[-1]
    L = open(os.path.join(d, "configs.dat")).read().splitlines()
    names = [w for w in L[0].split() if w.startswith("J")]
    cfg = [l.split() for l in L[1:] if l.strip()]
    R = {w[0]: parse(os.path.join(d, w[0] + ".out")) for w in cfg if os.path.exists(os.path.join(d, w[0] + ".out"))}
    ref = R["c111_ud"]["atoms"][0] if "c111_ud" in R and R["c111_ud"]["atoms"] else None
    data = []
    for w in cfg:
        nm, nfe, c = w[0], int(w[1]), np.array(w[2:], float)
        if nm not in R: qc.append((U, nm, "MISSING")); continue
        r = R[nm]; fl = []
        if not r["ok"]: fl.append("NOTCONV")
        if r["TS"] is not None and abs(r["TS"]) > 1e-5: fl.append("TS=%.1e" % r["TS"])
        if len(r["atoms"]) != nfe: fl.append("NOOCC")
        elif ref is not None:
            if max(abs(abs(a["mag"]) - abs(ref["mag"])) for a in r["atoms"]) > 0.3: fl.append("MOM")
            ov = min(float(np.dot(a["vec"], ref["vec"])) for a in r["atoms"])
            if ov < 0.99: fl.append("ORB%.3f" % ov)      # 0.99: local test showed meV-scale drift already at 0.97-0.98
        qc.append((U, nm, " ".join(fl) if fl else "OK"))
        if all(f.startswith("TS") for f in fl): data.append((nm, c, r["E"] / nfe * RY))
    if len(data) < 9: print("U=%s: only %d usable configs" % (U, len(data))); continue
    E = np.array([x[2] for x in data]); Cm = np.array([x[1] for x in data])
    for sn, sel in SETS.items():
        ix = [names.index(s) for s in sel]; M = np.hstack([np.ones((len(E), 1)), Cm[:, ix]])
        if np.linalg.matrix_rank(M) < M.shape[1]: print("U=%s %s: rank deficient" % (U, sn)); continue
        p = np.linalg.lstsq(M, E, rcond=None)[0]; res = E - M @ p; rms = math.sqrt(np.mean(res**2))
        loo = [np.linalg.lstsq(M[np.arange(len(E)) != k], E[np.arange(len(E)) != k], rcond=None)[0][1:]
               for k in range(len(E)) if np.linalg.matrix_rank(M[np.arange(len(E)) != k]) == M.shape[1]]
        sd = np.std(np.array(loo), axis=0) if loo else np.zeros(len(sel)); J = dict(zip(sel, p[1:]))
        intra = sum(Z[s]*J[s] for s in sel if not s.startswith("Jp")); inter = sum(Z[s]*J[s] for s in sel if s.startswith("Jp") and s != "Jpp1")
        rows.append((U, sn, len(E), rms, sel, p[1:], sd, intra, inter))
        print("U=%s %-14s N=%d rms=%.4f max=%.4f meV/Fe" % (U, sn, len(E), rms, np.max(np.abs(res))))
        for s, v, e in zip(sel, p[1:], sd): print("   %-5s J*S^2 = %9.4f +- %.4f meV   J(S=2) = %8.4f meV" % (s, v, e, v/4))
        print("   sum_intra zJS^2 = %.3f  sum_inter zJS^2 = %.3f meV  R_eff = -intra/inter = %s  E_layerflip = %.3f meV/Fe" % (
            intra, inter, "%.2f" % (-intra/inter) if inter > 0 else "-", inter))
with open("fecl2_J.dat", "w") as g:
    g.write("# U set Nconf rms(meV/Fe) J*S^2(meV)(LOO std) sum_intra sum_inter ; E=E0+sum J S.S, J>0 AFM\n")
    for U, sn, n, rms, sel, p, sd, a, b in rows:
        g.write("%s %s %d %.5f " % (U, sn, n, rms) + " ".join("%s=%.5f(%.5f)" % x for x in zip(sel, p, sd)) + " %.5f %.5f\n" % (a, b))
with open("fecl2_qc.dat", "w") as g:
    for q in qc: g.write("%s %-30s %s\n" % q)
bad = [q for q in qc if q[2] != "OK"]
print("QC: %d outputs, %d flagged (fecl2_qc.dat)" % (len(qc), len(bad)))
for q in bad[:15]: print("  ", *q)
