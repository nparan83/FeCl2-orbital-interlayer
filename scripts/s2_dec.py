# FeCl2 stage 2a decomposition: E_flip with (i) card_0 (U 4.47, V 1e-8: control, must reproduce DFT+U),
# (ii) U from U+V, V = 0, (iii) U = 4.47 with the U+V V. Inputs from EG/eg_U4.47_* (D3, production seeds).
import sys, os
sys.path.insert(0, os.getcwd())
import fecl2_s2 as s
C = s.load("S2/UV/card_final.txt")
K = {"c0": s.load("S2/UV/card_0.txt"),
     "uUVv0": {"U": dict(C["U"]), "V": [(l, b, 0.0) for l, b, v in C["V"]]},
     "u447vUV": {"U": {k: 4.47 for k in C["U"]}, "V": list(C["V"])}}
for tag in ("c0", "uUVv0", "u447vUV"):
    for f in ("afm_o22", "afm_o33", "afm_o11", "fm_o22", "fm_o33", "fm_o11"):
        n0 = "eg_U4.47_" + f; n = "d_%s_%s" % (tag, f)
        t = s.rd("EG/%s.in" % n0).replace("pseudo_dir = '../pseudo'", "pseudo_dir = '%s/pseudo'" % os.getcwd())
        t = t.replace("prefix = '%s'" % n0, "prefix = '%s'" % n).replace("outdir = './tmp_%s'" % n0, "outdir = './tmp_%s'" % n)
        assert "prefix = '%s'" % n in t and "pseudo_dir = '%s/pseudo'" % os.getcwd() in t, n
        s.wr("S2/DEC/%s.in" % n, s.put(t, s.write_card(K[tag], t))); print(n)
