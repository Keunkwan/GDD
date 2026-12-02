"""Ryu (2026a), Appendix A.3.3: numerical checks of M_B and M_H with the
balanced 3-by-3 Omega; and a check that fit_cells reproduces that Omega."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'python'))
import numpy as np
from gdd.core import fit_cells, ratio

cells = [(1, 1), (1, 2), (2, 1), (2, 2)]
Om = np.array([[1.0 if a == c and b == d else -0.5 if (a == c or b == d) else 0.25
                for (c, d) in cells] for (a, b) in cells])
for gam, MB_t, MH_t in (((0.3, 1, 1, 1.2), 1.2, 0.55), ((0.4, -1.1, -1, 1), 0.91, 1.05)):
    g = np.array(gam, float); b = Om @ g
    print(f"gamma={gam}: M_B={ratio(g, 3):.3f} (paper {MB_t}), M_H={ratio(b, 3):.3f} (paper {MH_t})")

rng = np.random.default_rng(0)
g = np.repeat(np.arange(3), 30); t = np.tile(np.arange(3), 30)
o = fit_cells(rng.normal(size=90), g, t, np.arange(90), 2, 2)
print("max |Omega(fit) - Omega(balanced)| =", np.abs(o['Om'] - Om).max())
