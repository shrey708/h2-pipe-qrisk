"""Cross-check our stress intensity factor against Sandia HELPR 2.1.

Needs HELPR from https://github.com/sandialabs/helpr (NOT the PyPI package named helpr).
    python scripts/crosscheck_helpr.py
Writes results/helpr_crosscheck.json.
"""
import json, pathlib, sys, warnings
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from h2risk.risk_model import Segment

warnings.filterwarnings("ignore")
from helpr.physics.pipe import Pipe
from helpr.physics.crack_initiation import DefectSpecification
from helpr.physics.environment import EnvironmentSpecification
from helpr.physics.material import MaterialSpecification
from helpr.physics.stress_state import InternalAxialHoopStress


def helpr_k(seg, a_t, p_mpa, method):
    t, od, length = seg.t_mm * 1e-3, seg.D_mm * 1e-3, seg.flaw_len_mm * 1e-3
    pipe = Pipe(outer_diameter=od, wall_thickness=t)
    mat = MaterialSpecification(yield_strength=358.5, fracture_resistance=55.0)
    env = EnvironmentSpecification(max_pressure=p_mpa, min_pressure=p_mpa, temperature=293, volume_fraction_h2=0.2)
    defect = DefectSpecification(flaw_depth=100 * a_t, flaw_length=length, surface="inside")
    hs = InternalAxialHoopStress(pipe, env, mat, defect, method)
    if method == "anderson":
        return float(np.squeeze(hs.calc_stress_intensity_factor(crack_depth=a_t * t, crack_length=length)[0]))
    # API 579: report the deepest point (phi = pi/2) and the surface point (phi = 0)
    return [float(np.squeeze(hs.calc_stress_intensity_factor(crack_depth=a_t * t, crack_length=length, phi=phi)[0]))
            for phi in (np.pi / 2, 0.0)]


if __name__ == "__main__":
    seg = Segment()
    rows = []
    for a_t in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80):
        ours = float(seg.k_applied(np.array([a_t]), seg.P_MPa)[0])
        row = {"a_t": a_t, "ours": ours, "helpr_anderson": helpr_k(seg, a_t, seg.P_MPa, "anderson")}
        try:
            row["helpr_api_deep"], row["helpr_api_surface"] = helpr_k(seg, a_t, seg.P_MPa, "api")
        except Exception as exc:                      # API tables have validity limits
            row["helpr_api_error"] = str(exc)[:80]
        rows.append(row)
        print(row)
    worst = max(abs(r["ours"] / r["helpr_anderson"] - 1) for r in rows)
    out = {"segment": {"D_mm": seg.D_mm, "t_mm": seg.t_mm, "P_MPa": seg.P_MPa, "flaw_len_mm": seg.flaw_len_mm},
           "rows": rows, "max_rel_diff_vs_helpr_anderson": worst}
    (ROOT / "results" / "helpr_crosscheck.json").write_text(json.dumps(out, indent=2))
    print("max relative difference vs HELPR anderson:", worst)
