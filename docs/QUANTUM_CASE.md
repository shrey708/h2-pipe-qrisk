# Where quantum computing could beat classical methods in this pipeline

The pipeline has six parts. Two are quantum: part 1 (electronic structure of hydrogen at an
iron trap) and part 5 (probability of failure). Neither shows an advantage today. This note
states, for each, why an advantage is possible, the condition under which it would appear,
and how we would test it.

## Part 1: binding energy at iron traps

- Why it matters: the failure probability moves from 4.8e-7 to 14% as the uncertainty in the
  trap binding energy grows from 0 to 0.2 eV (results/results.json, `pf_vs_Esig`). The target is
  about 0.01 eV (0.37 mHa).
- Classical state of the art: the largest exact (full CI) calculations reach about 10^12 to 10^15
  determinants (Gao et al., JCTC 2024, 26 electrons in 23 orbitals; Shayit et al., Nat. Commun.
  2025, numerically exact CI above 10^15 determinants). A half-filled active space of N orbitals has
  about C(N, N/2)^2 determinants: 7e12 at 24 orbitals, 1e34 at 60.
- Approximate methods (DMRG, selected CI, CCSD(T)) reach further, but for multi-iron,
  open-shell clusters their error is hard to certify. For the FeH molecule alone, six DFT
  functionals span 0.84 to 2.10 eV (results/feh_reference.json).
- Quantum route: phase estimation cost grows polynomially. Our double-factorised qubitisation
  estimates (1.6 mHa) grow about as N^3.7 in Toffoli count: 288 logical qubits and 3.4e7 Toffoli
  gates at 7 orbitals, 2,127 logical qubits and 3.0e9 at 24. Reaching 0.37 mHa costs roughly 4x more.
  For scale, FeMoco (76 orbitals) needs about 2,200 logical qubits and about four million physical
  qubits for about four days (Lee et al., PRX Quantum 2, 030305, 2021).
- Condition for an advantage: realistic trap clusters (our estimate 25 to 60 active orbitals)
  exceed exact methods, and approximate classical methods cannot reach 0.01 eV on them.
- Caveat: Lee et al., Nat. Commun. 14, 1952 (2023) found no evidence for a generic exponential
  quantum advantage in ground-state chemistry; any gain here is polynomial and problem-specific.
- Test: grow the cluster until E_b converges; compare SQD at 50 to 120 qubits with DMRG and
  embedded CCSD(T). If classical methods reach 0.01 eV, quantum is not needed for part 1.

## Part 5: rare-event probability

Costs fitted to our own runs (scripts/breakeven.py, results/breakeven.json), for P_f = 1.6e-5:

| Method | Cost model | Constant |
|---|---|---|
| Plain Monte Carlo | c / eps^2 | 61,619 |
| Subset simulation | c / eps^2 | 769 |
| Importance sampling at the design point | c / eps^2 | 6.2 |
| Ideal maximum-likelihood amplitude estimation | c / eps | 4,109 |

- Ideal amplitude estimation needs fewer queries than subset simulation below 19% relative
  error, and fewer than importance sampling only below 0.15%.
- Importance sampling is this strong because the test case has one dominant failure mode in four
  dimensions. With many failure modes or many correlated segments, importance sampling breaks
  down and subset simulation is the usual fallback. That is the window for amplitude estimation.
- Caveats: query counts are not wall-clock time; each query is a fault-tolerant circuit call
  (A and its inverse), far slower than a classical model evaluation. Our prototype builds A from
  a precomputed truth table, so it demonstrates mechanics only; an advantage needs A built from a
  distribution loader plus reversible arithmetic for K_I and K_IH. The 8-qubit grid also biases
  P_f by 11%.
- Test: a many-segment network problem where importance sampling fails, with a coherent oracle,
  compared against subset simulation on equal error.
