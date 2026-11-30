import sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from h2risk import bridge, classical, qae
from h2risk.risk_model import Segment


def test_bridge_monotonic_and_bounded():
    c = bridge.lattice_molfrac(7.0)
    th = bridge.coverage(c, np.linspace(0.1, 0.6, 20))
    assert np.all(np.diff(th) > 0) and th.min() >= 0 and th.max() <= 1
    assert np.all(np.diff(bridge.toughness_ratio(th)) < 0)


def test_no_hydrogen_means_air_toughness():
    assert abs(bridge.k_ih(80.0, 7.0, 0.31, x_h2=1e-12) - 80.0) < 1e-3


def test_importance_sampling_agrees_with_monte_carlo():
    seg = Segment.weld(E_sig=0.05)                         # common-event variant
    rng = np.random.default_rng(0)
    mc, _ = classical.monte_carlo(seg.g, 4, 2_000_000, rng)
    is_, _ = classical.importance_sampling(seg.g, 4, 50_000, rng)
    assert abs(is_ / mc - 1) < 0.1


def test_qae_circuit_matches_grid_truth():
    seg = Segment.weld(E_sig=0.05)
    probs, fail, p = qae.discretise(seg, bits=(2, 2, 1))
    res = qae.run_iqae(probs, fail, epsilon=0.005, shots=200)
    assert res["ci"][0] - 0.01 <= p <= res["ci"][1] + 0.01


def test_anderson_sif_is_linear_in_pressure_and_grows_with_depth():
    seg = Segment()
    a = np.linspace(0.05, 0.8, 16)
    k7, k14 = seg.k_applied(a, 5.0), seg.k_applied(a, 10.0)
    assert np.allclose(k14, 2 * k7) and np.all(np.diff(k7) > 0)


def test_design_point_lies_on_limit_surface():
    seg = Segment()
    u, beta, evals = classical.design_point(seg.g, 4)
    assert abs(seg.g(u)[0]) < 1e-4 and 3.0 < beta < 6 and evals < 5000


def test_bridge_reproduces_measured_x52_toughness_loss_within_10_points():
    c = bridge.lattice_molfrac(6.9, x_h2=1.0)
    drop = 1 - bridge.toughness_ratio(bridge.coverage(c, 0.311))
    assert abs(drop - 0.37) < 0.10


def test_noise_free_gate_level_circuit_matches_theory():
    seg = Segment.weld(E_sig=0.05, K_med=75.0)
    probs, fail, p = qae.discretise(seg, bits=(1, 1, 1), scheme="quantile")
    assert abs(p - 0.125) < 1e-12
    scan = qae.noisy_grover_scan(probs, fail, powers=(0, 1), p2q=0.0, p1q=0.0, readout=0.0, shots=20000)
    for row in scan["rows"]:
        assert abs(row["p_ideal"] - row["p_noisy"]) < 0.02


def test_sif_matches_helpr_reference_values():
    """Values produced by Sandia HELPR 2.1 ('anderson') for the default segment, see scripts/crosscheck_helpr.py."""
    import json
    ref = json.loads((pathlib.Path(__file__).resolve().parents[1] / "results" / "helpr_crosscheck.json").read_text())
    seg = Segment(**{k: ref["segment"][k] for k in ("D_mm", "t_mm", "P_MPa", "flaw_len_mm")})
    for row in ref["rows"]:
        assert abs(seg.k_applied(np.array([row["a_t"]]), seg.P_MPa)[0] / row["helpr_anderson"] - 1) < 1e-9


def test_narrower_binding_energy_uncertainty_lowers_risk():
    rng = np.random.default_rng(0)
    pf = []
    for es in (0.005, 0.02, 0.05):
        s = Segment(E_sig=es)
        u, _, _ = classical.design_point(s.g, 4)
        pf.append(classical.importance_sampling(s.g, 4, 200_000, rng, u)[0])
    assert pf[0] < pf[1] < pf[2]


def test_hardware_mle_recovers_amplitude_from_ideal_counts():
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "hardware"))
    import qae_job
    theta, shots = np.arcsin(np.sqrt(0.125)), 100_000
    ones = [round(shots * np.sin((2 * k + 1) * theta) ** 2) for k in qae_job.POWERS]
    assert abs(qae_job.mle(ones, shots, qae_job.POWERS) - 0.125) < 1e-3
    _, p = qae_job.build()
    assert abs(p - 0.125) < 1e-12
