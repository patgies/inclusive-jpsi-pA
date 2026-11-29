#!/usr/bin/env python3
# Gluon x g(x, mu^2) from MSHT20 LO for the p+p cross section, x = sqrt(m^2 + pT^2)/sqrt(s) exp(y).
# Needs: pip install parton, and the LHAPDF set MSHT20lo_as130 unpacked in ~/lhapdf (or the folder given).
# Usage: python3 scripts/xg_table.py 13000 3.25 [pdf folder]      (sqrt(s) in GeV, y)   Writes data/xg_MSHT20lo_<sqrts>_y<y>.dat

import sys, os
import numpy as np
from parton import mkPDF

SQRTS, Y = int(sys.argv[1]), float(sys.argv[2])
M, MC = 3.097, 1.5
QMIN = 1.0                      # lowest Q of the MSHT20lo_as130 grid [GeV]; below it the PDF is frozen
pdf = mkPDF("MSHT20lo_as130", 0, pdfdir=sys.argv[3] if len(sys.argv) > 3 else os.path.expanduser("~/lhapdf"))
xg = lambda x, mu2: pdf.xfxQ2(21, x, mu2)     # always xfxQ2 (mu^2 in GeV^2), never xfxQ (mu in GeV)

# Checks: at pT = 0 the scales m^2 and m^2 + pT^2 coincide; at small x the gluon grows with mu^2
x0 = M / SQRTS * np.exp(Y)
assert xg(x0, M**2) == xg(x0, M**2 + 0**2)
assert xg(x0, MC**2) < xg(x0, M**2) < xg(x0, M**2 + 1)
assert 4 < xg(0.006, 10) < 8, "x g(0.006, 10 GeV^2) should be about 6 for MSHT20 LO"

out = f"data/xg_MSHT20lo_{SQRTS}_y{Y:g}.dat"
with open(out, "w") as f:
    f.write(f"# MSHT20lo_as130 gluon x g(x, mu^2), x = sqrt(m^2 + pT^2)/sqrt(s) exp(y), sqrt(s) = {SQRTS} GeV, y = {Y:g}\n")
    f.write(f"# mu = mc/2 (frozen at the grid minimum mu = {QMIN} GeV), mu^2 = m^2 (paper, central), mu = 2 mc;\n")
    f.write("# last column mu^2 = m^4 as used for the published Figs. 3-4\n")
    f.write("# pt  mc/2  m2  2mc  published\n")
    for pt in np.arange(0, 10.01, 0.1):
        x = np.sqrt(M**2 + pt**2) / SQRTS * np.exp(Y)
        f.write(f"{pt:.1f} {xg(x, max(MC / 2, QMIN)**2):.5f} {xg(x, M**2):.5f} {xg(x, (2 * MC)**2):.5f} {xg(x, M**4):.5f}\n")
print("Wrote", out)
