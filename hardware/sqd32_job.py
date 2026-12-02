"""Hardware job 3: sample-based quantum diagonalisation at 32 qubits, where samples cannot cover the space.

System: N2 at 1.2 A, cc-pVDZ, CAS(10e,16o): 32 qubits, 4,368^2 = 19,079,424 determinants.
The 16-qubit test (sqd_job.py) was too small to tell device samples from random ones: the
samples covered almost the whole space. Here the sampled subspace is a small fraction of it,
so the comparison means something.

Three sources of bitstrings, post-processed identically (configuration recovery, then
diagonalisation in the sampled subspace, same samples_per_batch):
  1. the IBM device running the LUCJ circuit,
  2. the same LUCJ circuit simulated without noise (ffsim, exact sampling),
  3. uniformly random bitstrings (control).
Energies are compared with the exact CASCI energy.

    python hardware/sqd32_job.py submit  --backend ibm_kingston --shots 20000
    python hardware/sqd32_job.py fetch   --backend ibm_kingston --job <id>
    python hardware/sqd32_job.py exact            # CASCI reference, slow (tens of minutes)
    python hardware/sqd32_job.py analyze --backend ibm_kingston
"""
import argparse, json, time
import numpy as np
from common import get_backend, make_sampler, save, OUT

ATOM, BASIS, NCAS, NELEC = "N 0 0 0; N 0 0 1.2", "cc-pvdz", 16, (5, 5)
FULL_DIM = 4368 ** 2


def problem():
    from pyscf import gto, scf, mcscf, ao2mo, cc
    mol = gto.M(atom=ATOM, basis=BASIS, verbose=0)
    mf = scf.RHF(mol).run()
    mc = mcscf.CASCI(mf, NCAS, NELEC)
    h1, e_core = mc.get_h1eff()
    h2 = ao2mo.restore(1, mc.get_h2eff(), NCAS)
    ncore = mc.ncore
    frozen = list(range(ncore)) + list(range(ncore + NCAS, mol.nao_nr()))
    ccsd = cc.CCSD(mf, frozen=frozen).run(verbose=0)
    return mc, h1, h2, float(e_core), ccsd


def lucj(ccsd):
    import ffsim
    pairs = ([(p, p + 1) for p in range(NCAS - 1)], [(p, p) for p in range(0, NCAS, 4)])   # heavy-hex friendly
    return ffsim.UCJOpSpinBalanced.from_t_amplitudes(ccsd.t2, t1=ccsd.t1, n_reps=1, interaction_pairs=pairs)


def circuit(op):
    import ffsim
    from qiskit import QuantumCircuit, QuantumRegister
    q = QuantumRegister(2 * NCAS, "q")
    qc = QuantumCircuit(q)
    qc.append(ffsim.qiskit.PrepareHartreeFockJW(NCAS, NELEC), q)
    qc.append(ffsim.qiskit.UCJOpSpinBalancedJW(op), q)
    qc.measure_all()
    return qc


def sqd_energy(bits, h1, h2, e_core, spb, seed):
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian
    res = diagonalize_fermionic_hamiltonian(h1, h2, bits, samples_per_batch=spb, norb=NCAS, nelec=NELEC,
                                            num_batches=3, max_iterations=5, seed=np.random.default_rng(seed))
    return float(res.energy + e_core), int(np.prod(res.sci_state.amplitudes.shape))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["submit", "fetch", "exact", "analyze"])
    ap.add_argument("--backend", default="ibm_kingston")
    ap.add_argument("--shots", type=int, default=20000)
    ap.add_argument("--job")
    a = ap.parse_args()

    if a.mode == "exact":
        t0 = time.time()
        mc, h1, h2, e_core, ccsd = problem()
        mc.fcisolver.max_memory = 12000
        e = float(mc.kernel()[0])
        save("sqd32_exact.json", {"system": "N2 1.2 A cc-pVDZ CAS(10e,16o)", "e_casci": e, "e_hf": float(mc._scf.e_tot),
                                  "e_ccsd": float(ccsd.e_tot), "full_dim": FULL_DIM, "seconds": time.time() - t0})
        print("exact", e, "ccsd", ccsd.e_tot, "seconds", time.time() - t0)

    elif a.mode == "submit":
        import ffsim
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
        mc, h1, h2, e_core, ccsd = problem()
        backend, _ = get_backend(a.backend)
        pm = generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=7)
        pm.pre_init = ffsim.qiskit.PRE_INIT
        isa = pm.run(circuit(lucj(ccsd)))
        ops = isa.count_ops()
        meta = {"backend": a.backend, "qubits": 2 * NCAS, "two_qubit_gates": int(sum(v for g, v in ops.items() if g in ("cz", "ecr", "cx"))),
                "depth": int(isa.depth()), "shots": a.shots}
        print(meta)
        job = make_sampler(backend, False, a.shots).run([isa])
        meta["job_id"] = job.job_id()
        save(f"sqd32_{a.backend}_submitted.json", meta)
        print("job id:", job.job_id())

    elif a.mode == "fetch":
        from qiskit_ibm_runtime import QiskitRuntimeService
        res = QiskitRuntimeService().job(a.job).result()
        bits = res[0].data.meas.to_bool_array()
        np.save(OUT / f"sqd32_{a.backend}_bits.npy", np.packbits(bits, axis=1))
        print("saved", bits.shape)

    else:  # analyze
        import ffsim
        ex = json.load(open(OUT / "sqd32_exact.json"))
        mc, h1, h2, e_core, ccsd = problem()
        packed = np.load(OUT / f"sqd32_{a.backend}_bits.npy")
        hw = np.unpackbits(packed, axis=1)[:, : 2 * NCAS].astype(bool)
        n = len(hw)
        a_hw, b_hw = hw[:, NCAS:], hw[:, :NCAS]          # Qiskit order: high qubits (beta) first
        good = float(((a_hw.sum(1) == NELEC[0]) & (b_hw.sum(1) == NELEC[1])).mean())
        op = lucj(ccsd)
        vec = ffsim.apply_unitary(ffsim.hartree_fock_state(NCAS, NELEC), op, norb=NCAS, nelec=NELEC)
        ideal = ffsim.sample_state_vector(vec, norb=NCAS, nelec=NELEC, shots=n, seed=11,
                                          bitstring_type=ffsim.BitstringType.BIT_ARRAY, concatenate=True)
        rnd = np.random.default_rng(5).integers(0, 2, size=(n, 2 * NCAS)).astype(bool)
        rows = []
        for spb in (300, 1000):
            row = {"samples_per_batch": spb}
            for name, bits in (("hardware", hw), ("ideal_lucj", ideal), ("random", rnd)):
                e, dim = sqd_energy(bits, h1, h2, e_core, spb, seed=3)
                row[name] = {"error_mHa": (e - ex["e_casci"]) * 1e3, "subspace_dim": dim, "fraction_of_space": dim / FULL_DIM}
            rows.append(row); print(row)
        out = {"system": ex["system"], "qubits": 32, "full_dim": FULL_DIM, "shots": n, "fraction_correct_electron_count": good,
               "e_casci": ex["e_casci"], "hf_error_mHa": (ex["e_hf"] - ex["e_casci"]) * 1e3, "ccsd_error_mHa": (ex["e_ccsd"] - ex["e_casci"]) * 1e3,
               "rows": rows}
        save(f"sqd32_{a.backend}.json", out)
        print(json.dumps(out, indent=1))
