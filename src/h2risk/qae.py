"""Quantum amplitude estimation of the failure probability.

Two layers, kept separate on purpose:
  * circuit layer   : a real Qiskit circuit (state preparation + lookup oracle)
                      run with iterative QAE on a simulator. Small grids only.
  * oracle-model emulation : samples the exact outcome law sin^2((2k+1) theta)
                      to study query scaling at rare probabilities. This assumes
                      a perfect, noiseless oracle and is labelled as such.

HONEST CAVEAT: the oracle below is a lookup table built from a classical sweep
of every grid point. That sweep already tells you the answer. It validates the
circuit; it is not a speedup. A real advantage needs the limit state computed
in superposition (reversible arithmetic), which is fault-tolerant territory.
"""
import itertools
import numpy as np
from scipy import stats


def grid(n_qubits, lo=-4.0, hi=4.0, scheme="linear"):
    """Nodes in standard-normal space and their probabilities.

    'linear'  : equally spaced on [lo, hi], weights from the normal density.
                Reaches the tails, so it is the choice for rare events.
    'quantile': equal-probability bins, node at each bin's median. Sensible for
                the 1-2 qubit registers of a hardware-sized demo.
    """
    m = 2**n_qubits
    if scheme == "quantile":
        return stats.norm.ppf((np.arange(m) + 0.5) / m), np.full(m, 1.0 / m)
    u = np.linspace(lo, hi, m)
    w = stats.norm.pdf(u)
    return u, w / w.sum()


def discretise(segment, bits=(3, 3, 2), u_fixed=(0.0,), scheme="linear"):
    """Truth table over the joint grid of the first len(bits) variables.

    Remaining variables are frozen at u_fixed (default: pressure at its mean).
    Returns joint probabilities p[x], failure flags f[x] and the exact
    discretised failure probability sum(p * f).
    """
    grids = [grid(b, scheme=scheme) for b in bits]
    nodes = np.array(list(itertools.product(*[gr[0] for gr in grids])))
    probs = np.array([np.prod(c) for c in itertools.product(*[gr[1] for gr in grids])])
    fixed = np.tile(np.asarray(u_fixed, dtype=float), (len(nodes), 1))
    fail = segment.g(np.hstack([nodes, fixed])) <= 0
    return probs, fail, float(np.sum(probs[fail]))


def build_circuit(probs, fail):
    """A|0> = sum_x sqrt(p_x) |x>|f(x)>. Objective qubit is the last one."""
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import StatePreparation
    n = int(np.log2(len(probs)))
    amp = np.zeros(2 ** (n + 1))
    idx = np.arange(len(probs)) + (2**n) * fail.astype(int)
    amp[idx] = np.sqrt(probs)
    qc = QuantumCircuit(n + 1)
    qc.append(StatePreparation(amp / np.linalg.norm(amp)), range(n + 1))
    return qc, n


def grover_matrices(probs, fail):
    """Dense A and Q = A (2|0><0| - I) A^dagger (I - 2 P_good) for fast simulation."""
    from qiskit.quantum_info import Operator
    qc, n = build_circuit(probs, fail)
    A = Operator(qc).data
    w, _, vh = np.linalg.svd(A)                      # synthesis leaves ~1e-8 drift; project back
    A = w @ vh
    dim = A.shape[0]
    s0 = -np.eye(dim); s0[0, 0] = 1.0
    sf = np.ones(dim); sf[2**n:] = -1.0           # objective qubit is the top bit
    return A, A @ s0 @ A.conj().T @ np.diag(sf), n


def run_iqae(probs, fail, epsilon=0.01, alpha=0.05, shots=200, seed=7):
    """Iterative QAE (Grinko et al. 2021) on a noiseless statevector simulator.

    The Grover operator is passed as one dense unitary so that high powers are
    cheap to simulate. Gate counts for real hardware come from gate_cost().
    """
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import UnitaryGate
    from qiskit.primitives import StatevectorSampler
    from qiskit_algorithms import EstimationProblem, IterativeAmplitudeEstimation
    A, Q, n = grover_matrices(probs, fail)
    a_circ = QuantumCircuit(n + 1); a_circ.append(UnitaryGate(A, check_input=False), range(n + 1))

    class _DenseGrover(QuantumCircuit):
        """Q^k as a single dense unitary, so memory stays flat for large k."""
        def power(self, power, *args, **kwargs):
            c = QuantumCircuit(n + 1)
            m = np.linalg.matrix_power(Q, int(power))
            w, _, vh = np.linalg.svd(m)              # remove floating-point drift
            c.append(UnitaryGate(w @ vh, check_input=False), range(n + 1))
            return c

    q_circ = _DenseGrover(n + 1); q_circ.append(UnitaryGate(Q, check_input=False), range(n + 1))
    problem = EstimationProblem(state_preparation=a_circ, grover_operator=q_circ, objective_qubits=[n])
    sampler = StatevectorSampler(default_shots=shots, seed=seed)
    res = IterativeAmplitudeEstimation(epsilon_target=epsilon, alpha=alpha, sampler=sampler).estimate(problem)
    return {"estimate": float(res.estimation),
            "ci": [float(c) for c in res.confidence_interval],
            "oracle_queries": int(res.num_oracle_queries),
            "qubits": n + 1,
            "grover_powers": [int(k) for k in res.powers]}


def gate_cost(probs, fail):
    """Two-qubit gate count of ONE state preparation A on a CX basis.

    One Grover iteration costs roughly 2x this plus two reflections.
    """
    from qiskit import transpile
    qc, n = build_circuit(probs, fail)
    t = transpile(qc, basis_gates=["cx", "rz", "sx", "x"], optimization_level=1, seed_transpiler=1)
    return {"qubits": n + 1, "cx_per_A": int(t.count_ops().get("cx", 0)), "depth_per_A": int(t.depth())}


def emulate_mlae(p_true, max_power_exp, shots, rng, n_rep=200):
    """Ideal maximum-likelihood QAE (Suzuki et al. 2020), exponential schedule.

    Returns (rmse, oracle_queries). Queries counted as shots * (2k + 1) per power.
    """
    theta = np.arcsin(np.sqrt(p_true))
    ks = np.array([0] + [2**j for j in range(max_power_exp + 1)])
    queries = int(np.sum(shots * (2 * ks + 1)))
    cand = np.linspace(1e-9, min(np.pi / 2, 40 * theta), 200_001)
    arg = np.outer(2 * ks + 1, cand)
    log_s, log_c = np.log(np.sin(arg) ** 2 + 1e-300), np.log(np.cos(arg) ** 2 + 1e-300)
    est = np.empty(n_rep)
    for r in range(n_rep):
        hits = rng.binomial(shots, np.sin((2 * ks + 1) * theta) ** 2)
        ll = hits @ log_s + (shots - hits) @ log_c
        est[r] = np.sin(cand[np.argmax(ll)]) ** 2
    return float(np.sqrt(np.mean((est - p_true) ** 2))), queries


def noisy_grover_scan(probs, fail, powers=(0, 1, 2, 3, 4, 6, 8), p2q=3e-3, p1q=3e-4, readout=1e-2,
                      shots=20000, seed=11):
    """How many Grover iterations survive realistic gate noise?

    Builds the REAL gate-level circuit A, Q^k (no dense shortcuts), transpiles it
    to CX + single-qubit gates on all-to-all connectivity, and simulates with
    depolarising noise. Returns, per power k: ideal and noisy P(objective = 1)
    and the two-qubit gate count. All-to-all connectivity and uniform
    depolarising noise are optimistic compared with a heavy-hex device.
    """
    from qiskit import QuantumCircuit, transpile
    from qiskit.circuit.library import grover_operator
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel, ReadoutError, depolarizing_error
    A, n = build_circuit(probs, fail)
    oracle = QuantumCircuit(n + 1)
    oracle.z(n)
    Q = grover_operator(oracle, state_preparation=A)
    noise = NoiseModel()
    noise.add_all_qubit_quantum_error(depolarizing_error(p2q, 2), ["cx"])
    noise.add_all_qubit_quantum_error(depolarizing_error(p1q, 1), ["sx", "x"])
    noise.add_all_qubit_readout_error(ReadoutError([[1 - readout, readout], [readout, 1 - readout]]))
    sim = AerSimulator(noise_model=noise, seed_simulator=seed)
    theta = np.arcsin(np.sqrt(float(np.sum(probs[fail]))))
    rows = []
    for k in powers:
        qc = QuantumCircuit(n + 1, 1)
        qc.compose(A, inplace=True)
        for _ in range(k):
            qc.compose(Q, inplace=True)
        qc.measure(n, 0)
        tq = transpile(qc, basis_gates=["cx", "rz", "sx", "x"], optimization_level=1, seed_transpiler=1)
        counts = sim.run(tq, shots=shots).result().get_counts()
        rows.append({"k": int(k), "cx": int(tq.count_ops().get("cx", 0)),
                     "p_ideal": float(np.sin((2 * k + 1) * theta) ** 2),
                     "p_noisy": counts.get("1", 0) / shots})
    return {"qubits": n + 1, "p2q": p2q, "rows": rows}
