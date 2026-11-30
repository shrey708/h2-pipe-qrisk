"""Limit state for one vintage pipe segment. Failure when g(u) <= 0.

Random inputs live in standard-normal space u = (u_a, u_K, u_E, u_P) so that
every estimator (MC, IS, subset simulation, QAE grid) shares one definition.

Inputs follow the HELPR probabilistic demo and the literature (docs/INPUTS.md).
"""
from dataclasses import dataclass
import numpy as np
from . import bridge


@dataclass
class Segment:
    """One X52 line-pipe segment. Defaults follow Sandia HELPR's probabilistic demo
    (demo_probabilistic.ipynb) wherever HELPR specifies a value; toughness in air
    and the binding energy come from the literature. Sources: docs/INPUTS.md.
    """
    D_mm: float = 914.4          # 36 in outside diameter            [HELPR demo]
    t_mm: float = 10.31          # 0.406 in wall                     [HELPR demo]
    P_MPa: float = 5.861         # 850 psi mean maximum pressure     [HELPR demo]
    P_cov: float = 0.0235        # 20 psi standard deviation, +-3 sd [HELPR demo]
    x_h2: float = 0.20           # 20 % blend by volume
    a_med: float = 0.2453        # exp(3.2) % of wall, lognormal     [HELPR demo]
    a_sig: float = 0.17          # lognormal sigma, capped at 80 %   [HELPR demo]
    K_med: float = 120.0         # MPa sqrt(m), air, vintage base metal 100-150 [Manfredi & Otegui 2002]
    K_sig: float = 0.12          # lognormal sigma so that +-1.5 sd spans 100-144
    E_b: float = 0.311           # eV = 30 kJ/mol, grain-boundary trap [Serebrinsky 2004]
    E_sig: float = 0.01          # eV, target accuracy of the binding energy (about 1 kJ/mol) [scenario]
    chi: float = bridge.CHI_FE
    T: float = 293.0
    flaw_len_mm: float = 40.0    # 1.575 in surface length 2c        [HELPR demo]
    sif: str = "anderson"        # 'anderson' (verified against HELPR 2.1) or 'tada'
    ndim: int = 4

    @classmethod
    def base_metal(cls, **kw):
        return cls(**kw)

    @classmethod
    def weld(cls, **kw):
        """Vintage seam / girth weld: air toughness 40-75 MPa sqrt(m) in the literature."""
        return cls(**{"K_med": 55.0, "K_sig": 0.20, **kw})

    # ---- transforms -------------------------------------------------
    def physical(self, u):
        u = np.atleast_2d(u)
        a_t = np.clip(self.a_med * np.exp(self.a_sig * u[:, 0]), 0.01, 0.80)
        K_IC = self.K_med * np.exp(self.K_sig * u[:, 1])
        E_b = self.E_b + self.E_sig * u[:, 2]
        P = self.P_MPa * (1.0 + self.P_cov * np.clip(u[:, 3], -3.0, 3.0))
        return a_t, K_IC, E_b, P

    def k_applied(self, a_t, P):
        """Mode-I stress intensity factor (MPa sqrt(m)) of an internal axial surface flaw.

        'anderson': closed forms from Anderson, Fracture Mechanics, re-implemented
        to match the 'anderson' option of Sandia HELPR 2.1 (stress_state.py):
        K = min(finite-length solution, long-flaw solution).
        Verified against HELPR itself to machine precision: scripts/crosscheck_helpr.py.
        """
        a = a_t * self.t_mm * 1e-3
        t, Ro = self.t_mm * 1e-3, self.D_mm * 0.5e-3
        Ri = Ro - t
        if self.sif == "tada":
            sigma = P * self.D_mm / (2.0 * self.t_mm)
            F = 1.12 - 0.231 * a_t + 10.55 * a_t**2 - 21.72 * a_t**3 + 30.39 * a_t**4
            return sigma * F * np.sqrt(np.pi * a)
        c = self.flaw_len_mm * 0.5e-3
        ratio = np.minimum(a / c, 1.0)
        Q = 1.0 + 1.464 * ratio**1.65
        Rm_t = (Ro - 0.5 * t) / t
        xi = (2 * c) / t
        f_fin = (1.12 + 0.053 * xi + 0.0055 * xi**2) + (1 + 0.02 * xi + 0.0191 * xi**2) * (20 - Rm_t) ** 2 / 1400
        k_fin = P * Rm_t * np.sqrt(np.pi * a / Q) * f_fin
        rt = Ri / t
        A = (0.125 * rt - 0.25) ** 0.25 if 5 <= rt <= 10 else (0.2 * rt - 1) ** 0.25
        f_long = 1.1 + A * (4.951 * a_t**2 + 1.092 * a_t**4)
        k_long = 2 * P * Ro**2 / (Ro**2 - Ri**2) * np.sqrt(np.pi * a) * f_long
        return np.minimum(k_fin, k_long)

    def g(self, u):
        a_t, K_IC, E_b, P = self.physical(u)
        K_res = bridge.k_ih(K_IC, P, E_b, self.x_h2, self.chi, self.T)
        return K_res - self.k_applied(a_t, P)
