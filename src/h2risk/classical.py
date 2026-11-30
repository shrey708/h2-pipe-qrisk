"""Classical baselines. Each returns (estimate, number_of_g_evaluations).

DRAFT versions so the pipeline runs end to end; the teammate owns hardening
these (and swapping in HELPR for the limit state).
"""
import numpy as np
from scipy import optimize, stats


def monte_carlo(g, ndim, n, rng, batch=500_000):
    fails = 0
    done = 0
    while done < n:
        m = min(batch, n - done)
        fails += int(np.sum(g(rng.standard_normal((m, ndim))) <= 0))
        done += m
    return fails / n, n


def _hlrf(g, ndim, max_iter=100, h=1e-4):
    """Hasofer-Lind / Rackwitz-Fiessler iteration with forward-difference gradients."""
    u = np.zeros(ndim)
    evals = 0
    for _ in range(max_iter):
        pts = np.vstack([u, u + h * np.eye(ndim)])
        gv = g(pts)
        evals += ndim + 1
        grad = (gv[1:] - gv[0]) / h
        n2 = grad @ grad
        if n2 < 1e-20:
            return None, evals
        u_new = (grad @ u - gv[0]) / n2 * grad
        if np.linalg.norm(u_new - u) < 1e-6 and abs(gv[0]) < 1e-6:
            return u_new, evals
        u = 0.5 * u + 0.5 * u_new                       # damped step for stability
    return None, evals


def design_point(g, ndim, seed=0):
    """Most probable failure point: min |u| subject to g(u) = 0 (FORM).

    Tries the cheap HL-RF iteration first (tens to hundreds of evaluations).
    If that does not converge, falls back to a scatter search plus bisection,
    which is robust but costs ~1e5 evaluations. The returned count is the real cost.
    """
    u, evals = _hlrf(g, ndim)
    if u is not None and abs(g(u)[0]) < 1e-4:
        return u, float(np.linalg.norm(u)), evals + 1
    rng = np.random.default_rng(seed)
    best_u = None
    for scale in (2.0, 3.0, 4.5):
        pts = scale * rng.standard_normal((100_000, ndim))
        gv = g(pts)
        evals += len(pts)
        if np.any(gv <= 0):
            cand = pts[gv <= 0]
            best_u = cand[np.argmin(np.sum(cand**2, axis=1))]
            break
    if best_u is None:
        raise RuntimeError("no failing point found within 4.5 sigma; failure is too rare for this search")
    lo, hi = 0.0, 1.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if g(mid * best_u)[0] <= 0:
            hi = mid
        else:
            lo = mid
    evals += 40
    best_u = hi * best_u
    res = optimize.minimize(lambda v: v @ v, best_u, method="SLSQP",
                            constraints={"type": "eq", "fun": lambda v: g(v)[0]},
                            options={"maxiter": 300, "ftol": 1e-12})
    evals += res.nfev * (ndim + 2)
    if res.success and abs(g(res.x)[0]) < 1e-6 and res.fun <= best_u @ best_u + 1e-9:
        best_u = res.x
    return best_u, float(np.linalg.norm(best_u)), evals


def form(g, ndim):
    """First-order estimate Phi(-beta). Returns (estimate, evaluations)."""
    _, beta, evals = design_point(g, ndim)
    return float(stats.norm.sf(beta)), evals


def importance_sampling(g, ndim, n, rng, u_star=None):
    evals = 0
    if u_star is None:
        u_star, _, evals = design_point(g, ndim)
    u = rng.standard_normal((n, ndim)) + u_star
    w = np.exp(-u @ u_star + 0.5 * u_star @ u_star)       # phi(u) / phi(u - u*)
    return float(np.mean((g(u) <= 0) * w)), evals + n


def subset_simulation(g, ndim, n_level, rng, p0=0.1, rho=0.8, max_levels=12):
    """Au & Beck subset simulation with conditional (pCN-type) sampling."""
    u = rng.standard_normal((n_level, ndim))
    gv = g(u)
    evals = n_level
    pf = 1.0
    n_seed = int(p0 * n_level)
    for _ in range(max_levels):
        order = np.argsort(gv)
        thr = gv[order[n_seed - 1]]
        if thr <= 0:
            return pf * float(np.mean(gv <= 0)), evals
        pf *= p0
        seeds_u, seeds_g = u[order[:n_seed]], gv[order[:n_seed]]
        chains_u, chains_g = [seeds_u], [seeds_g]
        cur_u, cur_g = seeds_u.copy(), seeds_g.copy()
        for _ in range(int(1 / p0) - 1):
            cand = rho * cur_u + np.sqrt(1 - rho**2) * rng.standard_normal(cur_u.shape)
            cg = g(cand)
            evals += len(cand)
            acc = cg <= thr
            cur_u = np.where(acc[:, None], cand, cur_u)
            cur_g = np.where(acc, cg, cur_g)
            chains_u.append(cur_u.copy())
            chains_g.append(cur_g.copy())
        u, gv = np.vstack(chains_u), np.concatenate(chains_g)
    return pf * float(np.mean(gv <= 0)), evals
