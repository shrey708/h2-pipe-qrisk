"""Break-even between classical rare-event estimators and amplitude estimation, from our measured costs.

Each method's cost is fitted from results/results.json as
    classical:  N(eps) = c / eps^2     (Monte Carlo, importance sampling, subset simulation)
    quantum:    N(eps) = c / eps       (ideal maximum-likelihood amplitude estimation)
where eps is the relative RMSE of the failure-probability estimate and N counts model
evaluations (classical) or oracle queries (quantum). The crossover eps* = c_classical / c_quantum
is where the two need the same count. Queries are not wall-clock time: a fault-tolerant
oracle call is far slower than a classical evaluation, so these crossovers are necessary,
not sufficient, conditions for an advantage.
"""
import json, pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
r = json.load(open(ROOT / "results" / "results.json"))
p = r["reference"]["pf_blend20"]


def fit(rows, key, power):
    c = [row[key] * (row["rmse"] / p) ** power for row in rows]
    return float(np.median(c)), [round(x, 1) for x in c]


out = {"pf": p}
out["c_mc"] = (1 - p) / p
out["c_is"], out["c_is_points"] = fit(r["baselines"]["is"], "evals", 2)
out["c_sus"], out["c_sus_points"] = fit(r["baselines"]["sus"], "evals", 2)
out["c_qae"], out["c_qae_points"] = fit(r["qae"]["emulated_mlae"], "queries", 1)
for name in ("mc", "is", "sus"):
    out[f"crossover_eps_vs_{name}"] = out[f"c_{name}"] / out["c_qae"]
out["note"] = ("Ideal, noiseless query counts on the continuous failure probability. "
               "Excludes the grid bias and the cost of each fault-tolerant oracle call.")
(ROOT / "results" / "breakeven.json").write_text(json.dumps(out, indent=2))
print(json.dumps({k: v for k, v in out.items() if not k.endswith("points")}, indent=2))
