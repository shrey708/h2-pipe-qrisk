"""Part 1: electronic structure of the hydrogen-iron fragment.

STATUS: workflow stub. The only thing a quantum computer replaces in this
project is `solve_fragment`: the ground-state energy of a small correlated
active space. Geometry, embedding and everything downstream stay classical.

The toy below (an Fe-H diatomic, 9 electrons in 7 orbitals = 14 qubits) exists
to exercise the code path. ITS NUMBERS ARE NOT PHYSICALLY MEANINGFUL: with this
basis and active space the energy jumps between electronic states as the bond
length changes. Getting a transition-metal active space right is the main
chemistry bottleneck (see docs/ASSUMPTIONS.md, bottleneck B1).
"""
from dataclasses import dataclass

HARTREE_EV = 27.211386

# Literature-level inputs used by the risk model until Part 1 produces its own.
# kind: what the number is; value in eV; note: provenance / caveat.
LITERATURE = [
    {"site": "vacancy (tight-binding, anharmonic, 300 K)", "E_b_eV": 0.365, "note": "arXiv:1803.00600"},
    {"site": "vacancy (deuterium, experiment-derived)", "E_b_eV": 0.63, "note": "quoted in arXiv:1401.4530"},
    {"site": "grain boundary (model value)", "E_b_eV": 0.311, "note": "30 kJ/mol, Serebrinsky 2004 as used in arXiv:2011.07328, arXiv:2109.14447"},
    {"site": "high-angle grain boundaries (range)", "E_b_eV": (0.10, 0.62), "note": "10-60 kJ/mol, table in arXiv:2504.17532"},
    {"site": "dislocation field (range)", "E_b_eV": (0.10, 0.31), "note": "10-30 kJ/mol, same table"},
    {"site": "ferrite/cementite interface (range)", "E_b_eV": (0.10, 0.21), "note": "10-20 kJ/mol, same table"},
    {"site": "X70 reversible trap (thermal desorption)", "E_b_eV": 0.272, "note": "26.2 kJ/mol activation energy, SINTEF X70 study"},
]


@dataclass
class FragmentResult:
    label: str
    n_orbitals: int
    n_electrons: int
    qubits: int
    e_hf: float
    e_cas: float
    converged: bool


def solve_fragment(atom, spin, ncas, nelecas, basis="def2-svp", label=""):
    """Classical reference solver (exact diagonalisation in the active space).

    A quantum backend (sample-based diagonalisation on IBM hardware, later
    phase estimation) plugs in here and must reproduce `e_cas`.
    """
    from pyscf import gto, scf, mcscf
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
    mf = scf.ROHF(mol)
    mf.max_cycle, mf.level_shift = 200, 0.3
    mf.kernel()
    mc = mcscf.CASCI(mf, ncas, nelecas)
    mc.verbose = 0
    e_cas = mc.kernel()[0]
    return FragmentResult(label, ncas, nelecas, 2 * ncas, float(mf.e_tot), float(e_cas), bool(mf.converged))


def toy_feh_binding(r_angstrom=1.6):
    feh = solve_fragment(f"Fe 0 0 0; H 0 0 {r_angstrom}", 3, 7, 9, label="FeH")
    fe = solve_fragment("Fe 0 0 0", 4, 6, 8, label="Fe")
    h = solve_fragment("H 0 0 0", 1, 1, 1, label="H")
    e_bind = (fe.e_cas + h.e_cas - feh.e_cas) * HARTREE_EV
    return {"fragments": [feh.__dict__, fe.__dict__, h.__dict__],
            "toy_binding_eV": e_bind,
            "warning": "toy number, not physically meaningful"}


def qubits_for(n_spatial_orbitals):
    """Jordan-Wigner qubits for an active space (before any ancillas)."""
    return 2 * n_spatial_orbitals


# ----------------------------------------------------------------------
# Quantum code path, validated on a well-behaved molecule
# ----------------------------------------------------------------------
def active_space(atom, basis, spin, ncas, nelecas, frozen=None):
    """Return (h1, h2 [chemist, 4-index], e_core, exact CASCI energy or None, mf)."""
    from pyscf import gto, scf, mcscf, ao2mo
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
    mf = scf.RHF(mol) if spin == 0 else scf.ROHF(mol)
    mf.max_cycle, mf.level_shift = 200, (0.0 if spin == 0 else 0.3)
    mf.kernel()
    mc = mcscf.CASCI(mf, ncas, nelecas)
    mc.verbose = 0
    h1, e_core = mc.get_h1eff()
    h2 = ao2mo.restore(1, mc.get_h2eff(), ncas)
    return h1, h2, float(e_core), mc, mf


def sqd_validation(shot_counts=(2_000, 20_000, 200_000, 2_000_000), seed=1):
    """Sample-based quantum diagonalisation on N2 (10 electrons, 8 orbitals, 16 qubits).

    The 'quantum' samples come from a noiseless simulation of a one-layer LUCJ
    circuit (the ansatz IBM uses on hardware) seeded with CCSD amplitudes. On a
    device the only change is where the bitstrings come from. Purpose: prove
    the plumbing (integrals -> circuit -> samples -> subspace energy) and see
    how the error falls as shots grow.
    """
    import numpy as np
    import ffsim
    from pyscf import cc
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian
    ncas, nelec = 8, (5, 5)
    h1, h2, e_core, mc, mf = active_space("N 0 0 0; N 0 0 1.2", "sto-3g", 0, ncas, nelec)
    e_exact = float(mc.kernel()[0])
    ccsd = cc.CCSD(mf, frozen=[0, 1]).run(verbose=0)
    pairs = ([(q, q + 1) for q in range(ncas - 1)], [(q, q) for q in range(ncas)])
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(ccsd.t2, t1=ccsd.t1, n_reps=1, interaction_pairs=pairs)
    vec = ffsim.apply_unitary(ffsim.hartree_fock_state(ncas, nelec), op, norb=ncas, nelec=nelec)
    rng = np.random.default_rng(seed)
    rows = []
    for shots in shot_counts:
        bits = ffsim.sample_state_vector(vec, norb=ncas, nelec=nelec, shots=shots, seed=rng,
                                         bitstring_type=ffsim.BitstringType.BIT_ARRAY)
        res = diagonalize_fermionic_hamiltonian(h1, h2, bits, samples_per_batch=shots, norb=ncas, nelec=nelec,
                                                num_batches=1, max_iterations=3, seed=rng)
        rows.append({"shots": int(shots),
                     "unique_bitstrings": int(len(np.unique(bits, axis=0))),
                     "subspace_dim": int(np.prod(res.sci_state.amplitudes.shape)),
                     "error_mHa": float((res.energy + e_core - e_exact) * 1e3)})
    return {"system": "N2, sto-3g, CAS(10e,8o), 16 qubits", "full_dim": 3136,
            "e_exact": e_exact, "ccsd_error_mHa": float((ccsd.e_tot - e_exact) * 1e3), "rows": rows}


def fault_tolerant_estimate(orbital_counts=(7, 12, 18, 24), r=1.6):
    """Logical qubits and Toffoli gates for phase estimation on the Fe-H toy.

    Double-factorised qubitisation (von Burg et al. 2021) via pennylane.estimator,
    target error 1.6 mHa. Only the integrals are used, so the erratic CASCI
    energies of the toy do not matter here. A real trap site needs several Fe
    atoms, i.e. more orbitals than the largest row.
    """
    import pennylane as qml
    rows = []
    for n in orbital_counts:
        nelec = 9 + 2 * max(0, 0)            # 9 valence electrons: Fe 3d6 4s2 + H 1s
        h1, h2, _, _, _ = active_space(f"Fe 0 0 0; H 0 0 {r}", "def2-svp", 3, n, nelec)
        est = qml.estimator.DoubleFactorization(h1, h2, error=0.0016, chemist_notation=True)
        rows.append({"orbitals": n, "jw_qubits": 2 * n, "logical_qubits": int(est.qubits),
                     "toffoli_gates": float(est.gates), "lambda_Ha": float(est.lamb)})
    return rows


def lucj_circuit_stats(ncas=8, nelec=(5, 5)):
    """Gate counts of the one-layer LUCJ circuit used in sqd_validation, as a real Qiskit circuit."""
    import ffsim
    from pyscf import cc
    from qiskit import QuantumCircuit, QuantumRegister, transpile
    h1, h2, e_core, mc, mf = active_space("N 0 0 0; N 0 0 1.2", "sto-3g", 0, ncas, nelec)
    ccsd = cc.CCSD(mf, frozen=[0, 1]).run(verbose=0)
    pairs = ([(q, q + 1) for q in range(ncas - 1)], [(q, q) for q in range(ncas)])
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(ccsd.t2, t1=ccsd.t1, n_reps=1, interaction_pairs=pairs)
    q = QuantumRegister(2 * ncas, "q")
    qc = QuantumCircuit(q)
    qc.append(ffsim.qiskit.PrepareHartreeFockJW(ncas, nelec), q)
    qc.append(ffsim.qiskit.UCJOpSpinBalancedJW(op), q)
    qc.measure_all()
    pm = ffsim.qiskit.PRE_INIT
    t = transpile(pm.run(qc), basis_gates=["cx", "rz", "sx", "x"], optimization_level=1, seed_transpiler=1)
    ops = t.count_ops()
    return {"qubits": 2 * ncas, "cx": int(ops.get("cx", 0)), "depth": int(t.depth()),
            "one_body_terms": ncas**2, "two_body_terms": ncas**4,
            "determinants": 3136, "hf_bitstring_alpha": "00011111", "hf_bitstring_beta": "00011111"}
