# Ferryl transition-state add-on (`ferryl_ts.py`), 17 Dec 2026

Implements the revised plan in `step3c-ferryl-cs-plan.md`. It sits next to `step3c_survey.py` on pka-study and reuses its chemistry helpers.

## What it computes
B3LYP/def2-SVP, IEF-PCM water, ferryl quintet.
- **Systems:**
  - Taurine zwitterion C–S (TS seeded from scan point 4, d = 1.30 Å)
  - Taurine zwitterion C–N (point 4, 1.30 Å)
  - Butylammonium C–N (point 3, 1.45 Å)
  - **Benchmark: ferryl + acetone.** Measured to react by H-atom transfer only (Pestovsky & Bakac). TS guess built with d(O–H) = 1.30 Å and d(C–H) = 1.25 Å, then a constrained optimisation.
- **Per system:**
  - Reactant complex (unconstrained minimum from the lowest pre-peak scan point).
  - TS search: analytic Hessian read from file, so no finite differences.
  - Verification: one imaginary mode, ≥ 50% on C/H/O, |ν| ≥ 300 cm⁻¹.
  - Separated reactants optimised in PCM, with frequencies.
- **Outputs:**
  - ΔE(TS − RC).
  - ΔG‡ vs separated reactants at 25 and 121 °C.
  - k(121 °C), including the number of equivalent H.
  - Benchmark error against the measured acetone rate. Absolute barriers are trusted only if the error is ≤ 3 kcal/mol; otherwise only taurine-vs-lysine differences are used.

## Design choices from testing (workspace, STO-3G smoke run and unit tests)
- **Fragment guess for complex SCFs:** a block-diagonal density from separate substrate and ferryl SCFs. A cold start on the ferryl + acetone complex oscillated without converging; the fragment guess converged at once.
- **TS-like geometries:** the SCF is converged first at the reactant-like geometry, and that density is carried over.
- **Hessians in gas phase at the PCM geometries (default):**
  - Measured: gas Hessian of ferryl 192 s; the PCM Hessian was still running after more than twice that.
  - Used consistently for TSs and separated reactants, and stated in the limits.
  - `--hess-solvent pcm` is available.
- **Checks:**
  - The TS search with the Hessian read from file was verified on the HCN ⇌ HNC isomerisation: converged, with exactly one imaginary mode (−1218 cm⁻¹).
  - Peak and reactant-complex picking was checked against the real scan profiles.
  - Summary maths were checked on synthetic results.

## Cost (dry-run estimate)
~8–20 h wall on n2-standard-48, about $20–50, with automatic shutdown and a 36 h cap.

## Open item
The measured ferryl + acetone rate constant (25 °C, 0.1 M HClO₄, Pestovsky & Bakac aqueous Fe(IV) H-atom/hydride transfer study) still has to be taken from the paper. It's supplied afterwards with `--summarize --exp-k-acetone K`; the run doesn't need it.
