"""Run the whole draft pipeline and write results/results.json.

    python scripts/run_draft.py            # about 2 minutes on a laptop
"""
import json, pathlib, sys, time
import numpy as np
from scipy import optimize

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from h2risk import bridge, classical, electronic, qae
from h2risk.risk_model import Segment

rng = np.random.default_rng(2026)
out = {}
t0 = time.time()
seg = Segment()

# ---- Part 1: electronic structure --------------------------------------
out["electronic"] = electronic.toy_feh_binding()
out["electronic"]["literature"] = electronic.LITERATURE
out["electronic"]["sqd_validation"] = electronic.sqd_validation()
out["electronic"]["fault_tolerant"] = electronic.fault_tolerant_estimate()
out["electronic"]["lucj"] = electronic.lucj_circuit_stats()

# ---- Bridge: sensitivity and a check against measured toughness loss ----
c = float(bridge.lattice_molfrac(seg.P_MPa, seg.x_h2))
out["bridge"] = {"lattice_molfrac": c, "rows": []}
for e in np.round(np.arange(0.11, 0.52, 0.02), 3):
    th = float(bridge.coverage(c, e))
    out["bridge"]["rows"].append({"E_b": float(e), "theta": th, "K_ratio": float(bridge.toughness_ratio(th))})


def drop(p_h2_MPa, e_b):
    cc = bridge.lattice_molfrac(p_h2_MPa, x_h2=1.0)
    return float(1 - bridge.toughness_ratio(bridge.coverage(cc, e_b)))


# Gangloff: X52 toughness fell 37 % in 6.9 MPa hydrogen (quoted in doi:10.3390/met15010029)
e_cal = float(optimize.brentq(lambda e: drop(6.9, e) - 0.37, 0.1, 0.6))
out["bridge"]["experiment_check"] = {
    "measured_drop_X52_6p9MPa": 0.37, "model_drop_at_0p311eV": drop(6.9, 0.311),
    "E_b_that_reproduces_measurement_eV": e_cal,
    "model_drop_20pct_blend": drop(seg.x_h2 * seg.P_MPa, 0.311),
    "counter_example": "X52 base metal at 6.3 MPa H2: K_Q 68.0 -> 66.6, a 2 % drop (doi:10.3390/ma18143417)"}

# ---- Reference failure probability --------------------------------------
u_star, beta, form_evals = classical.design_point(seg.g, 4)
ref = float(np.mean([classical.importance_sampling(seg.g, 4, 400_000, rng, u_star)[0] for _ in range(10)]))
no_h2 = Segment(x_h2=1e-9)
us0, _, _ = classical.design_point(no_h2.g, 4)
ref0 = float(np.mean([classical.importance_sampling(no_h2.g, 4, 400_000, rng, us0)[0] for _ in range(5)]))
out["reference"] = {"pf_blend20": ref, "pf_no_h2": ref0, "beta": beta, "form_evals": form_evals,
                    "design_point_u": [float(x) for x in u_star],
                    "form": classical.form(seg.g, 4)[0]}

# ---- How the binding energy moves the risk number -----------------------
sweep = []
for e in np.round(np.arange(0.11, 0.52, 0.02), 3):
    s = Segment(E_b=float(e), E_sig=0.0)
    us, _, _ = classical.design_point(s.g, 4)
    sweep.append({"E_b": float(e), "pf": float(np.mean([classical.importance_sampling(s.g, 4, 200_000, rng, us)[0] for _ in range(3)]))})
out["pf_vs_Eb"] = sweep


def pf_of(s, n=300_000, reps=3):
    us, _, _ = classical.design_point(s.g, 4)
    return float(np.mean([classical.importance_sampling(s.g, 4, n, rng, us)[0] for _ in range(reps)]))


# THE pitch number: how uncertainty in the binding energy inflates the computed risk
out["pf_vs_Esig"] = [{"E_sig": es, "pf": pf_of(Segment(E_sig=es))}
                     for es in (0.0, 0.005, 0.01, 0.02, 0.03, 0.043, 0.07, 0.1, 0.2)]
out["pf_vs_blend"] = [{"x_h2": x, "pf": pf_of(Segment(x_h2=x))} for x in (0.01, 0.05, 0.10, 0.20, 0.50, 1.00)]
out["pf_weld_case"] = {"blend20": pf_of(Segment.weld()), "no_h2": pf_of(Segment.weld(x_h2=1e-9))}

# ---- Classical baselines: error versus model evaluations ----------------
def rmse(vals):
    return float(np.sqrt(np.mean((np.array(vals) - ref) ** 2)))

base = {"mc": [], "is": [], "sus": []}
for n in (10**4, 10**5, 10**6, 10**7):
    base["mc"].append({"evals": n, "rmse": float(np.sqrt(ref * (1 - ref) / n)), "kind": "analytic"})
for n in (300, 1000, 3000, 10000, 30000):
    v = [classical.importance_sampling(seg.g, 4, n, rng, u_star)[0] for _ in range(100)]
    base["is"].append({"evals": n + form_evals, "rmse": rmse(v)})
for n in (300, 1000, 3000, 10000):
    r = [classical.subset_simulation(seg.g, 4, n, rng) for _ in range(40)]
    base["sus"].append({"evals": int(np.mean([x[1] for x in r])), "rmse": rmse([x[0] for x in r])})
out["baselines"] = base

# ---- Quantum amplitude estimation ---------------------------------------
probs, fail, p_disc = qae.discretise(seg, bits=(3, 3, 2))
_, _, p_disc_f = qae.discretise(seg, bits=(5, 5, 4))
out["qae"] = {"grid_332": {"p_exact_on_grid": p_disc, "failing_states": int(fail.sum()), "states": int(len(fail))},
              "grid_554": {"p_exact_on_grid": p_disc_f},
              "gate_cost_332": qae.gate_cost(probs, fail),
              "iqae_332": [dict(qae.run_iqae(probs, fail, epsilon=e, alpha=0.05, shots=100), epsilon_target=e)
                           for e in (5.0e-6, 2.0e-6)]}
emu = []
for m in range(2, 10):
    r, q = qae.emulate_mlae(ref, m, 100, rng)
    emu.append({"queries": q, "rmse": r, "max_grover_power": 2**m})
out["qae"]["emulated_mlae"] = emu

# Hardware rehearsal: gate-level circuits under depolarising noise, on a
# deliberately stressed segment so the small grid has a visible failure region.
stressed = Segment.weld(E_sig=0.05, K_med=75.0)   # weld-like toughness: failure is common
scans = []
for bits in ((1, 1, 1), (2, 2, 1)):
    pr, fl, pg = qae.discretise(stressed, bits=bits, scheme="quantile")
    for p2q in (1e-3, 3e-3):
        sc = qae.noisy_grover_scan(pr, fl, p2q=p2q)
        sc.update({"bits": list(bits), "p_grid": pg})
        scans.append(sc)
out["qae"]["noise_scans"] = scans

out["runtime_s"] = time.time() - t0
(ROOT / "results").mkdir(exist_ok=True)
(ROOT / "results" / "results.json").write_text(json.dumps(out, indent=2))
print(json.dumps({"reference": out["reference"], "experiment_check": out["bridge"]["experiment_check"],
                  "iqae": out["qae"]["iqae_332"][0]}, indent=1))
print("runtime", round(out["runtime_s"], 1), "s")
