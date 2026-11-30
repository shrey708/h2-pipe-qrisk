import time, numpy as np
from pyscf import gto, scf, cc, lib, dft
lib.num_threads(2); H2EV = 27.211386; t0 = time.time()
def run(atom, spin, basis):
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
    mf = scf.UHF(mol); mf.max_cycle = 400; mf.level_shift = 0.2; mf.kernel()
    mo1, _, stable, _ = mf.stability(return_status=True)
    n = 0
    while not stable and n < 4:
        mf.kernel(mf.make_rdm1(mo1, mf.mo_occ)); mo1, _, stable, _ = mf.stability(return_status=True); n += 1
    c = cc.UCCSD(mf); c.max_cycle = 200; c.verbose = 0; c.kernel()
    et = c.ccsd_t()
    return mf.e_tot, c.e_tot, c.e_tot + et, mf.spin_square()[0], c.converged
for basis in ("def2-svp", "def2-tzvp"):
    h = scf.UHF(gto.M(atom="H 0 0 0", basis=basis, spin=1, verbose=0)).kernel()
    fe = run("Fe 0 0 0", 4, basis); print(basis, "Fe", np.round(fe[:3], 5), fe[3:], round(time.time() - t0, 1), flush=True)
    for r in (1.55, 1.65):
        m = run(f"Fe 0 0 0; H 0 0 {r}", 3, basis)
        print(basis, r, "De UHF %.2f CCSD %.2f CCSD(T) %.2f eV" % tuple((fe[i] + h - m[i]) * H2EV for i in range(3)), "S2", round(m[3], 3), m[4], round(time.time() - t0, 1), flush=True)
