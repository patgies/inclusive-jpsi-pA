#!/usr/bin/env python3
# Grid of the MSHT20 LO gluon x g(x, Q^2) for the open-charm code, which needs it inside the integral (x1 and the
# scale vary with the pair mass). Q below 1 GeV (grid minimum) is frozen.
# Usage (from the repository root): python3 open_charm/xg_grid.py [pdf folder]    Writes data/xg_MSHT20lo_grid.dat
# Format: nx nq / ln x values / ln Q^2 values / then nx rows of nq values of x g.

import sys, os
import numpy as np
from parton import mkPDF

pdf = mkPDF("MSHT20lo_as130", 0, pdfdir=sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/lhapdf"))
lnx = np.linspace(np.log(1e-6), 0, 241)          # x from 1e-6 (grid minimum) to 1
lnq2 = np.linspace(0, np.log(1e5), 121)          # Q^2 from 1 to 1e5 GeV^2
xg = np.array([[pdf.xfxQ2(21, np.exp(a), np.exp(b)) if a < 0 else 0.0 for b in lnq2] for a in lnx])
assert 4 < pdf.xfxQ2(21, 0.006, 10) < 8 and np.isfinite(xg).all()
with open("data/xg_MSHT20lo_grid.dat", "w") as f:
    f.write(f"{len(lnx)} {len(lnq2)}\n" + " ".join(f"{a:.8g}" for a in lnx) + "\n" + " ".join(f"{b:.8g}" for b in lnq2) + "\n")
    for row in xg:
        f.write(" ".join(f"{v:.6e}" for v in row) + "\n")
print("Wrote data/xg_MSHT20lo_grid.dat")
