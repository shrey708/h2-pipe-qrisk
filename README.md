# h2-pipe-qrisk

Entry by Spindle Global Inc. for the qBraid 2026 Quantum Applications Hackathon, Challenge 2 (resilient gas pipelines, partner GTI).

**Idea.** The failure risk of a vintage X52 pipeline carrying a 20% hydrogen blend hangs on one atomic quantity: how strongly hydrogen binds at traps in the steel (`E_b`). Better chemistry narrows a risk band that today spans orders of magnitude. The pipeline carries that number from atoms to an integrity decision in six parts, two of them quantum:

1. **Electronic structure (quantum).** Energy of hydrogen at an iron trap gives `E_b`. Sample-based quantum diagonalisation now, phase estimation on fault-tolerant hardware later.
2. **Uptake and trapping.** Sieverts' law and Oriani equilibrium give trap occupancy `theta`.
3. **Toughness in hydrogen.** Decohesion law with slope `chi = 0.89` (literature) gives `K_IH`.
4. **Crack driving force.** Anderson surface-flaw solution, equal to Sandia HELPR's Anderson option.
5. **Rare-event probability (quantum).** Amplitude estimation against importance sampling, subset simulation and Monte Carlo.
6. **Integrity decision.** Blend limit, pressure derate, weld excavation, reassessment interval.

## Status

| Piece | File | State |
|---|---|---|
| Electronic structure | `src/h2risk/electronic.py` | Sampling workflow run on ibm_kingston at 16 and 32 qubits; fault-tolerant resource estimate; Fe-H method study. E_b for a real iron trap cluster not yet computed (literature value 0.311 eV used) |
| Bridge | `src/h2risk/bridge.py` | Working |
| Risk model | `src/h2risk/risk_model.py` | Working, HELPR demo and literature inputs (docs/INPUTS.md) |
| Classical baselines | `src/h2risk/classical.py` | Working: Monte Carlo, FORM, importance sampling, subset simulation |
| Amplitude estimation | `src/h2risk/qae.py` | Working on simulator (9 qubits); 4-qubit test on ibm_kingston |
| HELPR cross-check | `scripts/crosscheck_helpr.py` | Done: crack solution equals HELPR 2.1 (Anderson) to machine precision; HELPR's API 579 option is up to 32% lower. Use github.com/sandialabs/helpr, not the PyPI package named `helpr` |
| IBM hardware jobs | `hardware/` | Run on ibm_kingston on 1 December 2026: QAE scan, SQD at 16 and 32 qubits (results/hardware/, hardware/README.md) |
| Fe-H bond study | `scripts/feh_*.py`, `results/feh_reference.json` | Done: method and basis spread of more than 2 eV against experiment 1.59 eV |
| Break-even analysis | `scripts/breakeven.py`, `docs/QUANTUM_CASE.md` | Done: where each quantum part could beat classical methods |

## Submission files

- `submission/Spindle_H2Pipe_Summary.pdf`: five-page summary for judges.
- `submission/Spindle_H2Pipe_Deck.pdf` and `submission/Spindle_H2Pipe_Deck.pptx`: the slide deck.
- `docs/flowcharts/*.drawio`: editable flowcharts.

## Run

```
pip install -r requirements.txt
python scripts/run_draft.py        # writes results/results.json, about 1 to 2 minutes
python docs/build_explainer.py     # rebuilds docs/explainer.html from docs/explainer_template.html
python scripts/crosscheck_helpr.py # optional, needs Sandia HELPR installed
python -m pytest -q
```

## Read first

- `docs/explainer.html`: early explainer with pictures, first numbers, assumptions, bottlenecks.
- `docs/INPUTS.md`: every input distribution and its source.
- `docs/ASSUMPTIONS.md`: every modelling choice and where it came from.
- `docs/pipeline.drawio`: editable pipeline diagram.

Results are a sensitivity study conditional on an existing flaw, not a field failure rate.

## Where quantum could win

See `docs/QUANTUM_CASE.md` for the conditions under which each quantum part could beat classical methods, with break-even points fitted to our runs (`scripts/breakeven.py`, `results/breakeven.json`).
