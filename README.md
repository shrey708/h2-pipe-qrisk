# h2-pipe-qrisk

Draft entry for the qBraid 2026 Quantum Applications Hackathon, Challenge 2 (resilient gas pipelines, partner GTI).

**Idea.** Carry one quantity from atoms to assets:

1. **Electronic structure (quantum target).** Energy of a small iron and hydrogen fragment gives the hydrogen binding energy `E_b` and the decohesion slope `chi`.
2. **Bridge (classical physics).** Sieverts' law, trap occupancy and a decohesion law turn `E_b` into toughness in hydrogen, `K_IH`.
3. **Risk model (classical).** `K_IH` against the crack driving force defines a limit state for one pipe segment under a 20% hydrogen blend.
4. **Estimators.** Monte Carlo, FORM, importance sampling and subset simulation (classical baselines) against quantum amplitude estimation.

## Status

| Piece | File | State |
|---|---|---|
| Electronic structure | `src/h2risk/electronic.py` | Partial. Sampling workflow validated on a 16-qubit test molecule, fault-tolerant estimate for Fe-H. Iron energies not yet trustworthy |
| Bridge | `src/h2risk/bridge.py` | Working |
| Risk model | `src/h2risk/risk_model.py` | Working, HELPR demo and literature inputs (docs/INPUTS.md) |
| Classical baselines | `src/h2risk/classical.py` | Working draft |
| Amplitude estimation | `src/h2risk/qae.py` | Working on simulator (9 qubits) plus gate-level noise rehearsal (4 and 6 qubits) |
| HELPR cross-check | `scripts/crosscheck_helpr.py` | Done: crack solution equals HELPR 2.1 (Anderson) to machine precision. Use github.com/sandialabs/helpr, not the PyPI package named `helpr` |
| IBM hardware jobs | `hardware/` | Written and dry-run on a noisy ibm_fez snapshot. Not yet run on a real device |
| Fe-H bond study | `scripts/feh_*.py`, `results/feh_reference.json` | Done: method and basis spread of more than 2 eV against experiment 1.59 eV |

## Run

```
pip install -r requirements.txt
python scripts/run_draft.py        # writes results/results.json, about 1 to 2 minutes
python docs/build_explainer.py     # rebuilds docs/explainer.html from docs/explainer_template.html
python scripts/crosscheck_helpr.py # optional, needs Sandia HELPR installed
python -m pytest -q
```

## Read first

- `docs/explainer.html`: pictures, first numbers, assumptions, bottlenecks.
- `docs/INPUTS.md`: every input distribution and its source.
- `docs/ASSUMPTIONS.md`: every modelling choice and where it came from.
- `docs/pipeline.drawio`: editable pipeline diagram.

Results are a sensitivity study conditional on an existing flaw, not a field failure rate.

## Where quantum could win

See `docs/QUANTUM_CASE.md` for the conditions under which each quantum part could beat classical methods, with break-even points fitted to our runs (`scripts/breakeven.py`, `results/breakeven.json`).
