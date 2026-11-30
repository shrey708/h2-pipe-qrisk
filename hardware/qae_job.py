"""Hardware job 1: amplitude estimation on the 4-qubit stressed instance.

    python hardware/qae_job.py                         # dry run on a noisy snapshot of ibm_fez
    python hardware/qae_job.py --backend ibm_fez       # submit to the real device
    python hardware/qae_job.py --retrieve <job_id> --backend ibm_fez

What it measures: P(flag = 1) after k Grover blocks, k = 0..4. Ideal value is
sin^2((2k+1) theta) with sin^2(theta) = 0.125. This is a noise study of the
circuit, not an advantage claim: the oracle is a lookup table.
"""
import argparse
import numpy as np
from common import get_backend, make_sampler, save
from h2risk import qae
from h2risk.risk_model import Segment

POWERS = (0, 1, 2, 3, 4)


def build():
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import grover_operator
    seg = Segment.weld(E_sig=0.05, K_med=75.0)
    probs, fail, p = qae.discretise(seg, bits=(1, 1, 1), scheme="quantile")
    A, n = qae.build_circuit(probs, fail)
    oracle = QuantumCircuit(n + 1)
    oracle.z(n)
    Q = grover_operator(oracle, state_preparation=A)
    circuits = []
    for k in POWERS:
        qc = QuantumCircuit(n + 1, 1)
        qc.compose(A, inplace=True)
        for _ in range(k):
            qc.compose(Q, inplace=True)
        qc.measure(n, 0)
        circuits.append(qc)
    return circuits, p


def mle(ones, shots, powers):
    """Maximum-likelihood amplitude from the counts at every Grover power (no noise model)."""
    cand = np.linspace(1e-4, np.pi / 2 - 1e-4, 200_001)
    ll = np.zeros_like(cand)
    for h, k in zip(ones, powers):
        pr = np.clip(np.sin((2 * k + 1) * cand) ** 2, 1e-12, 1 - 1e-12)
        ll += h * np.log(pr) + (shots - h) * np.log(1 - pr)
    return float(np.sin(cand[np.argmax(ll)]) ** 2)


def report(ones, shots, p_true, meta):
    theta = np.arcsin(np.sqrt(p_true))
    rows = [{"k": k, "two_qubit_gates": g, "p_ideal": float(np.sin((2 * k + 1) * theta) ** 2), "p_measured": h / shots}
            for k, g, h in zip(POWERS, meta["two_qubit_gates"], ones)]
    out = {**meta, "shots": shots, "p_true": p_true, "rows": rows,
           "estimate_k0_only": ones[0] / shots,
           "estimate_mle_k_le_1": mle(ones[:2], shots, POWERS[:2]),
           "estimate_mle_all_k": mle(ones, shots, POWERS)}
    for r in rows:
        print(r)
    print({k: out[k] for k in ("p_true", "estimate_k0_only", "estimate_mle_k_le_1", "estimate_mle_all_k")})
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--backend", default="fake_fez")
    ap.add_argument("--shots", type=int, default=4000)
    ap.add_argument("--retrieve")
    a = ap.parse_args()
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    backend, is_fake = get_backend(a.backend)
    circuits, p_true = build()
    pm = generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=7)
    isa = [pm.run(c) for c in circuits]
    twoq = [sum(v for g, v in c.count_ops().items() if g in ("cz", "ecr", "cx")) for c in isa]
    meta = {"backend": a.backend, "two_qubit_gates": twoq, "depth": [c.depth() for c in isa]}
    if a.retrieve:
        from qiskit_ibm_runtime import QiskitRuntimeService
        res = QiskitRuntimeService().job(a.retrieve).result()
    else:
        job = make_sampler(backend, is_fake, a.shots).run(isa)
        print("job id:", job.job_id())
        if not is_fake:
            save(f"qae_{a.backend}_submitted.json", {**meta, "job_id": job.job_id()})
            print("submitted. Fetch later with --retrieve", job.job_id())
            raise SystemExit
        res = job.result()
    ones = [int(r.data.c.get_counts().get("1", 0)) for r in res]
    print("saved", save(f"qae_{a.backend}.json", report(ones, a.shots, p_true, meta)))
