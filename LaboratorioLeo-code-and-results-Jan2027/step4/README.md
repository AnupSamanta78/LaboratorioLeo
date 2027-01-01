# Step 4: calibrated rate model of in-can taurine loss

| Script | What it does | Results |
|---|---|---|
| `step4_rate_model.py` | v0 (18 Dec 2026): GO/MGO fragment route only, calibrated to measured CML in canned pet foods | `../docs/step4/step4-rate-model-v0-results.md` |
| `step4_rate_model_v1.py` | v1 (20 Dec 2026): adds the direct sugar (Amadori) route from Step 2.3; single levers and a grid optimisation | `../docs/step4/step4-rate-model-v1-results.md` |

Run on any laptop in seconds (Python 3, `numpy`):

```
python3 step4_rate_model.py --test
python3 step4_rate_model_v1.py --test
```

Each writes a text report and a JSON file next to the script. Random seeds are fixed, so the output matches the published numbers exactly (v1 baseline: total in-can taurine loss 18.7%, 90% range 2.2–89%).

These scripts were recovered on 1 Jan 2027 from the working-session transcripts in which they were written and re-run to confirm they reproduce the published results.
