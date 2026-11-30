"""Bridge: electronic-structure outputs -> macroscopic toughness in hydrogen.

Chain (all classical, all established models, see docs/ASSUMPTIONS.md):
  1. Sieverts' law          C_L = S * sqrt(p_H2)                 lattice hydrogen
  2. Langmuir-McLean/Oriani theta = c / (c + exp(-E_b / kT))     coverage at the trap / interface
  3. HEDE decohesion        G_c(theta)/G_c(0) = 1 - chi*theta    (Serebrinsky 2004; Martinez-Paneda 2018)
  4. Griffith scaling       K_IH = K_IC * sqrt(1 - chi*theta)

The two inputs a quantum electronic-structure solver would supply are
E_b (binding / segregation energy, eV) and chi (decohesion slope).
"""
import numpy as np

KB_EV = 8.617333e-5      # eV/K
R_GAS = 8.314462         # J/mol/K
S_SIEVERTS = 0.077       # wppm / sqrt(MPa), ferritic steel (value quoted in arXiv:2401.11529)
WPPM_TO_MOLFRAC = 1e-6 * 55.845 / 1.008   # wppm H in Fe -> H atoms per Fe atom
V_H = 2.0e-6             # m^3/mol, partial molar volume of H in bcc Fe
CHI_FE = 0.89            # decohesion slope for iron, fitted to Jiang & Carter DFT (approx. 45% loss at theta=0.5)


def lattice_molfrac(p_total_MPa, x_h2=0.20, sigma_hyd_MPa=0.0, T=293.0):
    """Lattice hydrogen as atom fraction. Fugacity ~ partial pressure (fine below ~10 MPa)."""
    p_h2 = x_h2 * np.asarray(p_total_MPa, dtype=float)
    c = S_SIEVERTS * np.sqrt(p_h2) * WPPM_TO_MOLFRAC
    return c * np.exp(sigma_hyd_MPa * 1e6 * V_H / (R_GAS * T))


def coverage(c, E_b_eV, T=293.0):
    """Equilibrium occupancy of the trap / interface site."""
    return c / (c + np.exp(-np.asarray(E_b_eV, dtype=float) / (KB_EV * T)))


def toughness_ratio(theta, chi=CHI_FE):
    """K_IH / K_IC. Clipped so the model never returns a negative energy."""
    return np.sqrt(np.clip(1.0 - chi * theta, 1e-6, 1.0))


def k_ih(K_IC, p_total_MPa, E_b_eV, x_h2=0.20, chi=CHI_FE, T=293.0, sigma_hyd_MPa=0.0):
    c = lattice_molfrac(p_total_MPa, x_h2, sigma_hyd_MPa, T)
    return K_IC * toughness_ratio(coverage(c, E_b_eV, T), chi)
