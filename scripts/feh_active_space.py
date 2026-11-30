import sys, time, numpy as np
from pyscf import gto, scf, mcscf, mrpt, lib
from pyscf.mcscf import avas
lib.num_threads(2)
basis = sys.argv[1] if len(sys.argv) > 1 else "def2-svp"
H2EV = 27.211386; t0 = time.time()
def solve(atom, spin, labels, nroots, ss, pt2=True):
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
    mf = scf.ROHF(mol); mf.max_cycle = 300; mf.level_shift = 0.3; mf.kernel()
    ncas, nelecas, mo = avas.avas(mf, labels, canonicalize=False, threshold=0.5)
    mc = mcscf.CASSCF(mf, ncas, nelecas).state_average_([1.0 / nroots] * nroots)
    mc.fix_spin_(ss=ss); mc.max_cycle_macro = 200; mc.verbose = 0
    mc.kernel(mo)
    es = np.sort(np.array(mc.e_states)); out = {"ncas": ncas, "nelecas": nelecas, "conv": bool(mc.converged), "e0": float(es[0]), "gaps": np.round((es - es[0]) * H2EV, 3).tolist()}
    if pt2:
        ci = mcscf.CASCI(mf, ncas, nelecas); ci.fcisolver.nroots = nroots; ci.fix_spin_(ss=ss); ci.verbose = 0; ci.kernel(mc.mo_coeff)
        pt = mrpt.NEVPT(ci, root=int(np.argmin(ci.e_tot))); pt.verbose = 0; out["pt2"] = float(pt.kernel())
    return out
eh = float(scf.UHF(gto.M(atom="H 0 0 0", basis=basis, spin=1, verbose=0)).kernel())
fa = solve("Fe 0 0 0", 4, ["Fe 3d", "Fe 4s"], 5, 6.0); print("Fe", fa, round(time.time() - t0, 1), flush=True)
for r in (6.0, 1.55, 1.65):
    d = solve(f"Fe 0 0 0; H 0 0 {r}", 3, ["Fe 3d", "Fe 4s", "H 1s"], 6, 3.75)
    print(r, d["ncas"], d["nelecas"], d["conv"], "De_CASSCF %.3f  De_NEVPT2 %.3f eV" % ((fa["e0"] + eh - d["e0"]) * H2EV, (fa["e0"] + fa["pt2"] + eh - d["e0"] - d["pt2"]) * H2EV), d["gaps"], round(time.time() - t0, 1), flush=True)
