"""Hardware job 2: Part 1 sampling workflow (sample-based quantum diagonalisation).

    python hardware/sqd_job.py                         # dry run on a noisy snapshot of ibm_fez
    python hardware/sqd_job.py --backend ibm_fez       # submit to the real device
    python hardware/sqd_job.py --retrieve <job_id> --backend ibm_fez

System: N2 / sto-3g / CAS(10e,8o), 16 qubits, the same case validated noiselessly
in h2risk.electronic.sqd_validation. The device returns bitstrings; the energy is
computed classically in the sampled subspace, with configuration recovery to
repair bitstrings whose electron count was corrupted by noise.
This checks the workflow on hardware. It is not an advantage claim: the exact
answer for this case takes milliseconds classically.
"""
import argparse
import numpy as np
from common import get_backend, make_sampler, save
from h2risk import electronic

NCAS, NELEC = 8, (5, 5)


def build():
    import ffsim
    from pyscf import cc
    from qiskit import QuantumCircuit, QuantumRegister
    h1, h2, e_core, mc, mf = electronic.active_space("N 0 0 0; N 0 0 1.2", "sto-3g", 0, NCAS, NELEC)
    e_exact = float(mc.kernel()[0])
    ccsd = cc.CCSD(mf, frozen=[0, 1]).run(verbose=0)
    pairs = ([(q, q + 1) for q in range(NCAS - 1)], [(q, q) for q in range(NCAS)])
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(ccsd.t2, t1=ccsd.t1, n_reps=1, interaction_pairs=pairs)
    q = QuantumRegister(2 * NCAS, "q")
    qc = QuantumCircuit(q)
    qc.append(ffsim.qiskit.PrepareHartreeFockJW(NCAS, NELEC), q)
    qc.append(ffsim.qiskit.UCJOpSpinBalancedJW(op), q)
    qc.measure_all()
    return qc, h1, h2, e_core, e_exact


def postprocess(bit_array, h1, h2, e_core, e_exact, seed=3):
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian
    bits = bit_array.to_bool_array() if hasattr(bit_array, "to_bool_array") else np.asarray(bit_array)
    alpha, beta = bits[:, NCAS:], bits[:, :NCAS]            # ffsim layout: low qubits = spin-up
    good = (alpha.sum(1) == NELEC[0]) & (beta.sum(1) == NELEC[1])
    res = diagonalize_fermionic_hamiltonian(h1, h2, bit_array, samples_per_batch=min(len(bits), 2000), norb=NCAS, nelec=NELEC,
                                            num_batches=3, max_iterations=6, seed=np.random.default_rng(seed))
    return {"shots": int(len(bits)), "fraction_with_correct_electron_count": float(good.mean()),
            "subspace_dim": int(np.prod(res.sci_state.amplitudes.shape)), "full_dim": 3136,
            "e_exact": e_exact, "error_mHa": float((res.energy + e_core - e_exact) * 1e3)}


def random_control(n_samples, h1, h2, e_core, e_exact, seed=5):
    """Control: bitstrings drawn uniformly at random, no quantum computer involved.
    If this does as well as the device, the device samples carried no useful signal."""
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian
    rng = np.random.default_rng(seed)
    bits = rng.integers(0, 2, size=(n_samples, 2 * NCAS)).astype(bool)
    res = diagonalize_fermionic_hamiltonian(h1, h2, bits, samples_per_batch=min(n_samples, 2000), norb=NCAS, nelec=NELEC,
                                            num_batches=3, max_iterations=6, seed=rng)
    return {"subspace_dim": int(np.prod(res.sci_state.amplitudes.shape)), "error_mHa": float((res.energy + e_core - e_exact) * 1e3)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--backend", default="fake_fez")
    ap.add_argument("--shots", type=int, default=4000)
    ap.add_argument("--retrieve")
    a = ap.parse_args()
    import ffsim
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    backend, is_fake = get_backend(a.backend)
    qc, h1, h2, e_core, e_exact = build()
    pm = generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=7)
    pm.pre_init = ffsim.qiskit.PRE_INIT
    isa = pm.run(qc)
    ops = isa.count_ops()
    meta = {"backend": a.backend, "qubits": 2 * NCAS, "two_qubit_gates": int(sum(v for g, v in ops.items() if g in ("cz", "ecr", "cx"))),
            "depth": int(isa.depth()), "device_qubits_touched": len({isa.find_bit(q).index for inst in isa.data for q in inst.qubits})}
    print(meta)
    if a.retrieve:
        from qiskit_ibm_runtime import QiskitRuntimeService
        res = QiskitRuntimeService().job(a.retrieve).result()
    else:
        job = make_sampler(backend, is_fake, a.shots).run([isa])
        print("job id:", job.job_id())
        if not is_fake:
            save(f"sqd_{a.backend}_submitted.json", {**meta, "job_id": job.job_id()})
            print("submitted. Fetch later with --retrieve", job.job_id())
            raise SystemExit
        res = job.result()
    out = {**meta, **postprocess(res[0].data.meas, h1, h2, e_core, e_exact)}
    out["random_bitstring_control"] = random_control(out["shots"], h1, h2, e_core, e_exact)
    print(out)
    print("saved", save(f"sqd_{a.backend}.json", out))
