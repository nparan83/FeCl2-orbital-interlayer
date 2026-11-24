import re, sys
for f in sys.argv[1:]:
    t = open(f).read()
    ne = float(re.findall(r'number of electrons\s*=\s*([\d.]+)', t)[-1])
    ef = re.findall(r'the Fermi energy is\s*(-?[\d.]+)', t)[-1]
    blk = t.split('End of self-consistent calculation')[-1].split('the Fermi energy')[0]
    ks = re.split(r'\n\s*k =[^\n]*bands \(ev\):', blk)[1:]
    ev = [[float(x) for x in re.findall(r'-?\d+\.\d+', k.split('occupation numbers')[0])] for k in ks]
    nocc = int(round(ne))          # noncollinear: one electron per band
    vbm = max(e[nocc - 1] for e in ev); cbm = min(e[nocc] for e in ev)
    print('%s  nk=%d  nelec=%d  VBM=%.4f  CBM=%.4f  gap=%.3f eV  E_F=%s eV'
          % (f, len(ev), nocc, vbm, cbm, cbm - vbm, ef))
