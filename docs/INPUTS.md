# Model inputs and where they come from

Default segment = Sandia HELPR probabilistic demo (`examples/demo_probabilistic.ipynb`, HELPR 2.1) wherever HELPR gives a value.

| Input | Value in `Segment()` | Source |
|---|---|---|
| Outside diameter | 914.4 mm (36 in) | HELPR demo |
| Wall thickness | 10.31 mm (0.406 in) | HELPR demo |
| Maximum pressure | Normal, mean 5.861 MPa (850 psi), s.d. 0.138 MPa (20 psi), cut at +-3 s.d. | HELPR demo |
| Flaw depth | Lognormal in % of wall, mu 3.2, sigma 0.17 (median 24.5 %), cap 80 % | HELPR demo |
| Flaw length 2c | 40.0 mm (1.575 in), fixed | HELPR demo |
| Hydrogen fraction | 0.20 by volume | scenario; HELPR poster case uses U(0, 0.2) |
| Toughness in air, base metal | Lognormal, median 120, sigma 0.12 (MPa sqrt m) | vintage X46/X52 base metal K_IC 100-150 (Manfredi and Otegui 2002, quoted in the 2023 hydrogen blending review, Int. J. Hydrogen Energy) |
| Toughness in air, weld case (`Segment.weld()`) | Lognormal, median 55, sigma 0.20 | weld metal ~40 (same source); X52 girth weld K_Q 52.0, further weld-region set 74.3, base metal 68.0 (doi:10.3390/ma18143417) |
| Binding energy E_b | 0.311 eV (30 kJ/mol) | grain-boundary value in arXiv:2011.07328, arXiv:2109.14447 |
| Uncertainty of E_b | 0.01 eV default; swept 0 to 0.2 eV | scenario variable. Literature spread for grain boundaries is 10-60 kJ/mol (arXiv:2504.17532) |
| Decohesion slope chi | 0.89 | arXiv:2011.07328 (fit to Jiang and Carter DFT) |
| Sieverts constant | 0.077 wppm MPa^-0.5 | arXiv:2401.11529 |

Not used yet but recorded:
- ASME B31.12 minimum toughness in hydrogen: 55 MPa sqrt m (HELPR demo uses it directly as fracture resistance).
- Sandia sensitivity study (SAND2024-09668C): X52, 7.92 mm wall, MOP 5.38 MPa, flaw depth U(5, 30) %, fracture resistance U(55, 75).
- Yield strength: 52 ksi nominal in HELPR; one vintage X52 measured at 325 +- 4 MPa. Needed once the failure assessment diagram is added.
- Measured toughness in hydrogen: X52 base metal K_IH 104 MPa sqrt m at 6.9 MPa (Hoover 1981); 37 % loss at 6.9 MPa (Gangloff).

## HELPR cross-check
`scripts/crosscheck_helpr.py` compares `Segment.k_applied` with HELPR 2.1. Result in `results/helpr_crosscheck.json`:
our Anderson implementation equals HELPR's to machine precision; HELPR's API 579 deepest-point solution is lower by up to about 30 % at mid depths.
HELPR must be installed from https://github.com/sandialabs/helpr. Its API 579 option looks for data tables in `<site-packages>/../dist-packages/data`; copy `src/helpr/data` there if it reports a missing `Table_9B12.nc`.
