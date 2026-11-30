"""Build docs/explainer.html from results/results.json and results/helpr_crosscheck.json.

    python docs/build_explainer.py
"""
import json, math, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
R = json.loads((ROOT / "results" / "results.json").read_text())
HX = json.loads((ROOT / "results" / "helpr_crosscheck.json").read_text())
TPL = (ROOT / "docs" / "explainer_template.html").read_text(encoding="utf-8")
FEH = json.loads((ROOT / "results" / "feh_reference.json").read_text())
HWQ = json.loads((ROOT / "results" / "hardware" / "qae_fake_fez.json").read_text())
HWS = json.loads((ROOT / "results" / "hardware" / "sqd_fake_fez.json").read_text())
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
ref, ref0 = R["reference"]["pf_blend20"], R["reference"]["pf_no_h2"]
E, X, Q = R["electronic"], R["bridge"]["experiment_check"], R["qae"]


def sci(x, d=1):
    e = math.floor(math.log10(abs(x)))
    return f"{x / 10**e:.{d}f} × 10<sup>{e}</sup>"


def log_chart(points, xr, yr, xticks, yticks, xlabel, ylabel, aria, tip, cls="s-qae", logx=False, band=None, notes=()):
    """Single-series line chart with a log y axis. points: [(x, y)]."""
    W, H, L, RM, T, B = 760, 330, 66, 30, 22, 48
    fx = (lambda v: math.log10(v)) if logx else (lambda v: v)
    px = lambda v: L + (fx(v) - fx(xr[0])) / (fx(xr[1]) - fx(xr[0])) * (W - L - RM)
    py = lambda v: T + (yr[1] - math.log10(v)) / (yr[1] - yr[0]) * (H - T - B)
    o = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">']
    if band:
        o.append(f'<rect class="band" x="{px(band[0]):.1f}" y="{T}" width="{px(band[1]) - px(band[0]):.1f}" height="{H - T - B}"/>')
        o.append(f'<text class="tick" x="{(px(band[0]) + px(band[1])) / 2:.1f}" y="{T + 14}" text-anchor="middle">{band[2]}</text>')
    for v, lab in xticks:
        o.append(f'<line class="grid" x1="{px(v):.1f}" y1="{T}" x2="{px(v):.1f}" y2="{H - B}"/><text class="tick" x="{px(v):.1f}" y="{H - B + 18}" text-anchor="middle">{lab}</text>')
    for k in yticks:
        o.append(f'<line class="grid" x1="{L}" y1="{py(10.0**k):.1f}" x2="{W - RM}" y2="{py(10.0**k):.1f}"/><text class="tick" x="{L - 8}" y="{py(10.0**k) + 4:.1f}" text-anchor="end">10{str(k).translate(SUP)}</text>')
    o.append(f'<text class="axis" x="{(L + W - RM) / 2:.0f}" y="{H - 8}" text-anchor="middle">{xlabel}</text>')
    o.append(f'<text class="axis" x="14" y="{(T + H - B) / 2:.0f}" text-anchor="middle" transform="rotate(-90 14 {(T + H - B) / 2:.0f})">{ylabel}</text>')
    o.append(f'<polyline class="ln {cls}" points="' + " ".join(f"{px(x):.1f},{py(y):.1f}" for x, y in points) + '"/>')
    for x, y in points:
        o.append(f'<circle class="pt {cls}" cx="{px(x):.1f}" cy="{py(y):.1f}" r="4.5"><title>{tip(x, y)}</title></circle>')
    for x, y, text, dx, dy, anchor in notes:
        o.append(f'<text class="lab" x="{px(x) + dx:.1f}" y="{py(y) + dy:.1f}" text-anchor="{anchor}">{text}</text>')
    o.append("</svg>")
    return "\n".join(o)


# ---- chart: risk versus uncertainty of the binding energy --------------------
es = [(max(x["E_sig"], 0.003), x["pf"]) for x in R["pf_vs_Esig"]]
lab = {0.01: ("0.01 eV: target", 10, 14, "start"), 0.043: ("0.043 eV: chemical accuracy", 10, 14, "start"), 0.2: ("0.2 eV: spread in the literature", -8, 18, "end")}
notes = [(x, y, lab[x][0], lab[x][1], lab[x][2], lab[x][3]) for x, y in es if x in lab]
chart_sig = log_chart(es, (0.0028, 0.25), (-7, 0), [(0.003, "exact"), (0.005, "0.005"), (0.01, "0.01"), (0.02, "0.02"), (0.043, "0.043"), (0.1, "0.1"), (0.2, "0.2")],
                      range(-7, 1), "Uncertainty of the hydrogen binding energy (eV, one standard deviation)", "Computed failure probability",
                      "Computed failure probability rises from about 5 in ten million when the binding energy is known exactly to about 14 percent at 0.2 electron volt uncertainty.",
                      lambda x, y: f"uncertainty {x:.3f} eV: P_f = {y:.1e}", logx=True, notes=notes)
rows_sig = "".join(f"<tr><td>{x['E_sig']:.3f}</td><td>{x['pf']:.1e}</td></tr>" for x in R["pf_vs_Esig"])
pf_sig = {x["E_sig"]: x["pf"] for x in R["pf_vs_Esig"]}

# ---- chart: risk versus the binding energy itself -------------------------------
eb = [(x["E_b"], x["pf"]) for x in R["pf_vs_Eb"]]
chart_eb = log_chart(eb, (0.10, 0.52), (-12.5, 0), [(v, f"{v:.1f}") for v in (0.1, 0.2, 0.3, 0.4, 0.5)], range(-12, 1, 2),
                     "Hydrogen binding energy at the trap, E_b (eV)", "Failure probability",
                     "Failure probability climbs about eleven orders of magnitude as the binding energy goes from 0.25 to 0.40 electron volts.",
                     lambda x, y: f"E_b = {x:.2f} eV: P_f = {y:.1e}", band=(0.267, 0.353, "0.31 ± 0.043 eV"))
rows_eb = "".join(f"<tr><td>{x:.2f}</td><td>{y:.1e}</td></tr>" for x, y in eb)

# ---- chart: estimators ----------------------------------------------------------
W, H, L, RG, T, B = 760, 380, 64, 150, 20, 48
X0, X1, Y0, Y1 = 2.5, 7.2, -2.2, 0.45
px = lambda x: L + (math.log10(x) - X0) / (X1 - X0) * (W - L - RG)
py = lambda y: T + (Y1 - math.log10(y)) / (Y1 - Y0) * (H - T - B)
series = [("mc", "Plain Monte Carlo", [(p["evals"], p["rmse"] / ref) for p in R["baselines"]["mc"]]),
          ("sus", "Subset simulation", [(p["evals"], p["rmse"] / ref) for p in R["baselines"]["sus"]]),
          ("qae", "Ideal amplitude estimation", [(p["queries"], p["rmse"] / ref) for p in Q["emulated_mlae"]]),
          ("is", "Importance sampling", [(p["evals"], p["rmse"] / ref) for p in R["baselines"]["is"]])]
c = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Relative error of four estimators against the number of model evaluations. Importance sampling needs the fewest, plain Monte Carlo the most, ideal amplitude estimation sits between.">']
for e in range(3, 8):
    c.append(f'<line class="grid" x1="{px(10**e):.1f}" y1="{T}" x2="{px(10**e):.1f}" y2="{H - B}"/><text class="tick" x="{px(10**e):.1f}" y="{H - B + 18}" text-anchor="middle">10{str(e).translate(SUP)}</text>')
for v, t in ((0.01, "1%"), (0.1, "10%"), (1.0, "100%")):
    c.append(f'<line class="grid" x1="{L}" y1="{py(v):.1f}" x2="{W - RG}" y2="{py(v):.1f}"/><text class="tick" x="{L - 8}" y="{py(v) + 4:.1f}" text-anchor="end">{t}</text>')
c.append(f'<text class="axis" x="{(L + W - RG) / 2:.0f}" y="{H - 8}" text-anchor="middle">Limit-state evaluations (classical) or oracle queries (quantum)</text>')
c.append(f'<text class="axis" x="14" y="{(T + H - B) / 2:.0f}" text-anchor="middle" transform="rotate(-90 14 {(T + H - B) / 2:.0f})">Relative error (RMSE / P_f)</text>')
dy = {"mc": 4, "sus": 4, "qae": -9}
rows_est = ""
for key, name, pts in series:
    rows_est += "".join(f"<tr><td>{name}</td><td>{x:,.0f}</td><td>{y * 100:.1f}%</td></tr>" for x, y in pts)
    pts = [(x, y) for x, y in pts if 10**Y0 <= y <= 10**Y1 and 10**X0 <= x <= 10**X1]
    c.append(f'<polyline class="ln s-{key}" points="' + " ".join(f"{px(x):.1f},{py(y):.1f}" for x, y in pts) + '"/>')
    for x, y in pts:
        c.append(f'<circle class="pt s-{key}" cx="{px(x):.1f}" cy="{py(y):.1f}" r="4.5"><title>{name}: {x:,.0f} evaluations, {y * 100:.1f}% error</title></circle>')
    if key == "is":
        c.append(f'<text class="lab" x="{px(pts[0][0]):.1f}" y="{py(pts[0][1]) - 12:.1f}">{name}</text>')
    else:
        c.append(f'<text class="lab" x="{px(pts[-1][0]) + 10:.1f}" y="{py(pts[-1][1]) + dy[key]:.1f}">{name}</text>')
c.append("</svg>")
chart_est = "\n".join(c)

# ---- tables --------------------------------------------------------------------
helpr_rows = "".join(f"<tr><td>{r['a_t'] * 100:.0f}%</td><td>{r['ours']:.2f}</td><td>{r['helpr_anderson']:.2f}</td><td>{r.get('helpr_api_deep', float('nan')):.2f}</td></tr>"
                     for r in HX["rows"] if r["a_t"] in (0.05, 0.15, 0.25, 0.4, 0.6, 0.8))
api_diffs = [r["helpr_api_deep"] / r["ours"] - 1 for r in HX["rows"] if "helpr_api_deep" in r]
sqd_rows = "".join(f"<tr><td>{r['shots']:,}</td><td>{r['unique_bitstrings']}</td><td>{r['subspace_dim']:,} of 3,136</td><td>{r['error_mHa']:.1f}</td></tr>" for r in E["sqd_validation"]["rows"])
ft_rows = "".join(f"<tr><td>{r['orbitals']}</td><td>{r['jw_qubits']}</td><td>{r['logical_qubits']:,}</td><td>{sci(r['toffoli_gates'])}</td></tr>" for r in E["fault_tolerant"])


def scan_rows(bits):
    sc = [x for x in Q["noise_scans"] if x["bits"] == bits and x["p2q"] == 0.003][0]
    return "".join(f"<tr><td>{r['k']}</td><td>{r['cx']:,}</td><td>{r['p_ideal']:.2f}</td><td>{r['p_noisy']:.2f}</td></tr>" for r in sc["rows"])


is_best = [x for x in R["baselines"]["is"] if x["rmse"] / ref < 0.05][0]
qae_best = [x for x in Q["emulated_mlae"] if x["rmse"] / ref < 0.05][0]
iq = Q["iqae_332"][0]
theta = math.asin(math.sqrt(Q["grid_332"]["p_exact_on_grid"]))

feh_rows = "".join(f"<tr><td>{r['method']}</td><td>{r['basis']}</td><td>{r['lo']:.2f} to {r['hi']:.2f}</td><td>{r['note']}</td></tr>" for r in FEH["rows"])
hwq_rows = "".join(f"<tr><td>{r['k']}</td><td>{r['two_qubit_gates']}</td><td>{r['p_ideal']:.2f}</td><td>{r['p_measured']:.2f}</td></tr>" for r in HWQ["rows"])
feh_all = [r["lo"] for r in FEH["rows"]] + [r["hi"] for r in FEH["rows"]]

subs = {
    "FEH_ROWS": feh_rows, "FEH_LO": f"{min(feh_all):.1f}", "FEH_HI": f"{max(feh_all):.1f}",
    "HWQ_ROWS": hwq_rows, "HWQ_K0": f"{HWQ['estimate_k0_only']:.3f}", "HWQ_K1": f"{HWQ['estimate_mle_k_le_1']:.3f}", "HWQ_ALL": f"{HWQ['estimate_mle_all_k']:.3f}",
    "HWS_2Q": str(HWS["two_qubit_gates"]), "HWS_GOOD": f"{HWS['fraction_with_correct_electron_count'] * 100:.0f}", "HWS_DIM": f"{HWS['subspace_dim']:,}",
    "HWS_ERR": f"{HWS['error_mHa']:.2f}", "HWS_CTRL_DIM": f"{HWS['random_bitstring_control']['subspace_dim']:,}", "HWS_CTRL_ERR": f"{abs(HWS['random_bitstring_control']['error_mHa']):.2f}",
    "REF": sci(ref), "REF0": sci(ref0), "PF_EXACT": sci(pf_sig[0.0]), "PF_001": sci(pf_sig[0.01]), "PF_043": f"{pf_sig[0.043] * 100:.1f}%",
    "PF_02": f"{pf_sig[0.2] * 100:.0f}%", "RATIO_SIG": f"{pf_sig[0.2] / pf_sig[0.01]:,.0f}",
    "CHART_SIG": chart_sig, "ROWS_SIG": rows_sig, "CHART_EB": chart_eb, "ROWS_EB": rows_eb, "CHART_EST": chart_est, "ROWS_EST": rows_est,
    "HELPR_ROWS": helpr_rows, "HELPR_MAXDIFF": f"{HX['max_rel_diff_vs_helpr_anderson']:.0e}",
    "API_LO": f"{min(api_diffs) * 100:.0f}", "API_HI": f"{max(api_diffs) * 100:+.0f}",
    "DROP_MODEL": f"{X['model_drop_at_0p311eV'] * 100:.0f}", "E_CAL": f"{X['E_b_that_reproduces_measurement_eV']:.3f}", "DROP_BLEND": f"{X['model_drop_20pct_blend'] * 100:.0f}",
    "WELD": f"{R['pf_weld_case']['blend20'] * 100:.0f}%", "WELD0": f"{R['pf_weld_case']['no_h2'] * 100:.0f}%",
    "SQD_ROWS": sqd_rows, "CCSD_ERR": f"{E['sqd_validation']['ccsd_error_mHa']:.1f}", "FT_ROWS": ft_rows,
    "LUCJ_CX": f"{E['lucj']['cx']}", "LUCJ_DEPTH": f"{E['lucj']['depth']}",
    "IS_EVALS": f"{is_best['evals']:,}", "QAE_QUERIES": f"{qae_best['queries']:,}", "MC_NEED": f"{(1 - ref) / (ref * 0.042**2):,.0f}",
    "IQAE_EST": f"{iq['estimate']:.3e}", "GRID_P": f"{Q['grid_332']['p_exact_on_grid']:.3e}", "IQAE_Q": f"{iq['oracle_queries']:,}",
    "FAIL_STATES": str(Q["grid_332"]["failing_states"]), "THETA": f"{theta:.4f}", "K_OPT": f"{math.pi / (4 * theta):.0f}",
    "CX_A": str(Q["gate_cost_332"]["cx_per_A"]), "CX_NEED": sci(2 * Q["gate_cost_332"]["cx_per_A"] * math.pi / (4 * theta), 0),
    "GRID_ERR": f"{abs(Q['grid_332']['p_exact_on_grid'] / ref - 1) * 100:.0f}",
    "SCAN4": scan_rows([1, 1, 1]), "SCAN6": scan_rows([2, 2, 1]),
    "FORM_EVALS": str(R["reference"]["form_evals"]),
}
html = TPL
for k, v in subs.items():
    assert "@@" + k + "@@" in html, k
    html = html.replace("@@" + k + "@@", v)
assert "@@" not in html, html[html.index("@@"):html.index("@@") + 40]
(ROOT / "docs" / "explainer.html").write_text(html, encoding="utf-8")
print("wrote", len(html), "bytes")
