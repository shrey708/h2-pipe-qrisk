# Assumptions, sources and open items

Status key: [P] placeholder invented for the draft, [L] taken from literature, [V] still to be verified against the primary source.

## Bridge physics
- [L] Sieverts' law, solubility S = 0.077 wppm MPa^-0.5 for ferritic pipeline steel (value quoted in arXiv:2401.11529).
- [L] Fugacity taken equal to hydrogen partial pressure. Reasonable below roughly 10 MPa.
- [L] Trap occupancy from Oriani equilibrium in Langmuir-McLean form, theta = c / (c + exp(-E_b/kT)).
- [L] Decohesion law G_c(theta)/G_c(0) = 1 - chi*theta with chi = 0.89 for iron (arXiv:2011.07328, arXiv:2109.14447: best fit to Jiang and Carter DFT).
- [P] Griffith scaling K_IH = K_IC*sqrt(1 - chi*theta). Overstates the effect for ductile steel where plastic work dominates.
- [L] One trap type, E_b = 0.311 eV (30 kJ/mol, grain boundaries, Serebrinsky 2004 via arXiv:2011.07328). Measured ranges are far wider: 10-60 kJ/mol for high-angle grain boundaries (arXiv:2504.17532).
- Check: the bridge predicts a 40% toughness loss for X52 in 6.9 MPa H2 against 37% measured (Gangloff, quoted in doi:10.3390/met15010029). Counter-example: 2% measured at 6.3 MPa (doi:10.3390/ma18143417).
- [P] No crack-tip hydrostatic stress enhancement (parameter exists, default off).
- Not modelled: HELP and other plasticity mechanisms, nuclear quantum effects, kinetics, oxygen inhibition.

## Risk model
- Inputs: see docs/INPUTS.md. Geometry, pressure and flaw statistics follow the HELPR probabilistic demo; toughness in air and the binding energy come from the literature.
- [L] Crack driving force: Anderson closed form, verified against HELPR 2.1 to machine precision (scripts/crosscheck_helpr.py).
- The flaw is assumed present, so P_f is conditional on a flaw of about 25 % wall depth.
- Static fracture only. No fatigue crack growth, no failure assessment diagram plastic-collapse axis (both exist in HELPR).
- Default uncertainty of E_b is 0.01 eV, a target, not a property of any existing method.

## Amplitude estimation
- Grid: equally spaced nodes on [-4, 4] in standard-normal space, 3 + 3 + 2 qubits, pressure fixed at its mean.
- Oracle: lookup table from a classical sweep of all grid points. Validates the circuit, gives no speedup.
- Simulation: noiseless statevector; the Grover operator is applied as one dense unitary.
- Scaling curve: ideal maximum-likelihood QAE emulation (perfect oracle, no noise).

## Bottlenecks
- B1 Chemistry: transition-metal active spaces are hard to set up; the toy fragment hops between electronic states.
- B2 No near-term advantage for sample-based diagonalization against classical selected CI (arXiv:2501.07231, arXiv:2608.05314).
- B3 QAE oracle needs reversible arithmetic for a real speedup; quadratic speedups are unlikely to pay off on early fault-tolerant machines (Babbush et al., PRX Quantum 2021).
- B4 Importance sampling with a FORM design point beats ideal QAE on this smooth four-variable problem.
- B5 The atoms-to-toughness chain is unvalidated end to end.

## Part 1 tests
- Sampling validation uses N2 / sto-3g / CAS(10e,8o), a one-layer LUCJ circuit seeded by CCSD and simulated without noise. It checks plumbing only.
- Fault-tolerant estimate: double-factorised qubitisation at 1.6 mHa via pennylane.estimator, on Fe-H / def2-svp integrals. Logical counts only, no error-correction overhead.
- B6 The sampling method plateaus near 17 mHa on the test molecule (coupled cluster: 5.9 mHa).
- B7 (closed) HELPR installed from GitHub and cross-checked.

## Hardware rehearsal
- Depolarising noise, 0.1% and 0.3% two-qubit error, 1% readout error, all-to-all connectivity. Optimistic relative to a heavy-hex device.
- Stressed segment: weld-like toughness (median 75) and 0.05 eV uncertainty, quantile grid, so that a 4 or 6 qubit register has a visible failure region (P = 0.125 and 0.1875).

## Fe-H bond study (round 4)
- Active space chosen with AVAS (Fe 3d, Fe 4s, H 1s), state-averaged CASSCF with spin penalty, NEVPT2 on the lowest root.
- Sanity check passed: D_e at 6.0 A is -0.01 eV. Bond energies are still basis- and method-dependent by more than 1 eV; several SCF / CC runs did not converge (flagged in results/feh_reference.json).
- B8 On 16 qubits the sampling job is indistinguishable from random bitstrings after configuration recovery.

## Hardware dry runs
- Device model: qiskit-ibm-runtime FakeFez snapshot through AerSimulator. Real calibration will differ.
- No error mitigation in the dry run; DD and twirling are enabled only for real backends.
