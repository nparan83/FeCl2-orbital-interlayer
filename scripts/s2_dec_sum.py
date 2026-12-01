# summary of s2_dec runs: class of every run (a1g / PP / PQ / QQ / AP), E_flip per card and class
import sys, os, glob
sys.path.insert(0, os.getcwd())
import fecl2_eg as e, fecl2_hp as h
RY = 13605.693122994; P, _ = h.pref(); T = e.refs(P); R = {}; L = []
def cls(r):
    a = r["atoms"]
    if min(x["n1"] - x["n2"] for x in a) < 0.5: return "split"
    f = ["A" if x["v"][0] ** 2 > 0.8 else e.fam(x["v"], T)[0] for x in a]
    return "a1g" if f == ["A", "A"] else "".join(sorted(f))
for f in sorted(glob.glob("S2/DEC/d_*.out")):
    r = e.parse(f); n = os.path.basename(f)[:-4]; tag, m = n.split("_")[1:3]
    k = cls(r) if r["ok"] else "NOTCONV"
    L.append("%-22s %-7s %s" % (n, k, "%.8f" % r["E"] if r["ok"] else "-"))
    if r["ok"]: R.setdefault((tag, k, m), []).append(r["E"])
for tag in ("c0", "uUVv0", "u447vUV"):
    for k in ("a1g", "PP", "PQ", "QQ", "AP"):
        if (tag, k, "afm") in R and (tag, k, "fm") in R:
            L.append("E_flip %-8s %-4s = %.4f meV/Fe" % (tag, k, (min(R[(tag, k, "fm")]) - min(R[(tag, k, "afm")])) / 2 * RY))
L.append("ref: DFT+U U_LR (v1d) PP 0.7461 PQ 0.7214 QQ 0.7608 a1g 0.7687; U+V (s2_ozet) PP 0.8436 PQ 0.8138 QQ 0.8601 a1g 0.8737")
L.append("U+V card: " + open("S2/UV/card_final.txt").read().split("\n")[1] + " | " + open("S2/UV/card_final.txt").read().split("\n")[2])
open("s2_dec_ozet.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
