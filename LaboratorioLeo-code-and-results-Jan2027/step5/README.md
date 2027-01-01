# Step 5: optimising processing conditions

`step5_optimise.py` (20 Dec 2026) runs Bayesian optimisation (Gaussian process + expected improvement) over eight processing factors, using the Step 4 v1 rate model, and compares it with a 6,000-point random search. Results: `../docs/step5/step5-optimisation-results.md`.

Run on any laptop in about 15 seconds (Python 3, `numpy`, `scipy`, `scikit-learn`):

```
python3 step5_optimise.py
```

It writes `step5_report.txt` and `step5_results.json`. Seeds are fixed, so the output matches the published numbers (moderate recipe: taurine loss 18.8% → 1.8%, about 90% lower).

Recovered on 1 Jan 2027 from the working-session transcript in which it was written and re-run to confirm it reproduces the published results.
