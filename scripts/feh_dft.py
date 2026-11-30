import time, json, numpy as np
from pyscf import gto, dft, lib
lib.num_threads(2); H2EV = 27.211386; t0 = time.time(); out = {}
def e(atom, spin, xc):
    mol = gto.M(atom=atom, basis="def2-tzvp", spin=spin, verbose=0)
    mf = dft.UKS(mol); mf.xc = xc; mf.grids.level = 4; mf.max_cycle = 300; mf.level_shift = 0.2; mf.kernel()
    return mf.e_tot, mf.converged
for xc in ("pbe", "blyp", "tpss", "b3lyp", "pbe0", "tpssh"):
    fe, c1 = e("Fe 0 0 0", 4, xc); h, _ = e("H 0 0 0", 1, xc)
    best = max(((fe + h - e(f"Fe 0 0 0; H 0 0 {r}", 3, xc)[0]) * H2EV, r) for r in (1.50, 1.58, 1.66))
    out[xc] = {"De_eV": round(best[0], 3), "r": best[1]}
    print(xc, out[xc], c1, round(time.time() - t0, 1), flush=True)
print(out)
