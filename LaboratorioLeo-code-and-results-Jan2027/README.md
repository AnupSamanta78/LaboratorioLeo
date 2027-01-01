# LaboratorioLeo: taurine loss in retorted wet dog food

Independent research on how canning (retorting) wet dog food damages nutrients, with a focus on **taurine**. The work combines classical computing (DFT, NEVPT2, DMRG, a calibrated rate model and Bayesian optimization) with a hybrid quantum–classical workflow on IBM Quantum hardware.

- **Plain-language results (Steps 1–2.2):** [RESULTS.md](RESULTS.md)
- **Full write-up of all steps:** [paper/preprint-v2/LaboratorioLeo-preprint-v2.pdf](paper/preprint-v2/LaboratorioLeo-preprint-v2.pdf)
- **Step-by-step results, plans and decisions:** [docs/](docs/)
- **Public website:** https://claude.ai/artifact/1rtaihZXYfLBaCr8PBYWBf (a copy of the page is in [website/index.html](website/index.html))

## Headline findings (December 2026)

| Route | Finding |
|---|---|
| Metal-driven sugar fragments (Steps 1–2.2) | Copper and iron speed sugar fragmentation by ~10⁵–10⁶. Per molecule taurine is ~7–8× more vulnerable than lysine, but this route damages only ~1% of taurine per can. |
| Direct reaction with sugars (Step 2.3) | Taurine reacts with sugars about as readily as lysine per molecule (Amadori barrier 22.7 vs 21.9 kcal/mol). This is the main route. |
| Oxygen-derived oxidants (Step 3) | No taurine-selective oxidant route was found. |
| Rate model (Step 4) | Estimated in-can taurine loss ~19% (90% range 2–89%). |
| Process optimization (Step 5) | A moderate recipe (time–temperature profile, pH, reducing sugar) cuts modeled taurine loss by ~90%. |
| Quantum workflow | Seven ibm_fez runs: exact barriers reproduced within 0.2 kcal/mol at 20–32 qubits; hardware samples beat random guessing at 24 and 64 qubits; no signal at ~4,000 two-qubit gates. Workflow validation, not quantum advantage. |

All results are computational predictions and need laboratory confirmation. The study covers chemistry inside the can only: it makes no claims about dog health or about specific products.

## Repository layout

| Folder | What it holds | Status |
|---|---|---|
| `step2_1/` | DFT of copper/iron + phosphate-catalysed sugar breakdown (routes A2, B2, C) | Complete |
| `step2_2/screening/` | xTB screening: glyoxal, methylglyoxal and malondialdehyde vs taurine and lysine | Complete |
| `step2_2/pilot/` | DFT: phosphate-catalysed lock-in step, taurine vs lysine | Complete |
| root: `build_cel.py`, `hydride_tau.py`, `run_cel.sh`, `run_hydride.sh`, `report_*.py` | DFT: the irreversible hydride shift to N-carboxyethyl-taurine vs the CEL analogue | Complete |
| root: `sqd_cu_32q.py`, `README_32q.md`; `sqd_quantum/` | Cu–glyoxal SQD on IBM `ibm_fez` at 20 and 32 qubits | Complete |
| root: `sqd_cu_52q.py`, `README_52q.md` | Cu–glyoxal SQD at 64 qubits (`--ncas 32`) with error suppression | Complete |
| root: `sqd_fe_32q.py`, `README_fe32.md` | Fe(III)–sugar SQD at 32 qubits, with null control | Complete |
| root: `fe_spin_states.py`, `README_step3b.md`, `sqd_feo2.py`, `README_feo2.md` | Step 3b: iron spin-state DFT survey; Fe–O₂ CASCI/NEVPT2 and SQD at 24 and 64 qubits | Complete |
| root: `step3c_survey.py`, `sqd_sugar_feo2.py`, `run_step3c_classical.sh`, `ferryl_ts.py`, `ferryl_sqd_quantum.py` | Step 3c: oxygen route (sugar–Fe–O₂, Fenton, radical and ferryl attack) and the 24-qubit ferryl run | Complete |
| root: `report_step2_3.py` | Step 2.3 report script (see the correction note in `docs/step2/maillard-step2_3-results.md`) | Complete |
| root: `shallow_test.py` | Simulation: shallow circuit vs CCSD-seeded circuit vs random bitstrings (Fe–O₂, 24 qubits) | Complete |
| `step4/` | Calibrated rate model, v0 and v1, with reports | Complete |
| `step5/` | Bayesian optimisation of processing conditions, with report | Complete |
| `docs/step1/` … `docs/step5/` | Results, plans and assessments for each step (Markdown) | Complete |
| `docs/quantum/` | Results for all seven IBM Quantum runs, plus circuit studies | Complete |
| `paper/preprint-v2/` | Preprint v2: LaTeX source, bibliography, figures, PDF, markup PDF (line numbers), Word version | Draft for review |
| `paper/preprint-v1/` | Preprint v1 (Steps 1–3): LaTeX source and PDF | Superseded by v2 |
| `website/` | Copy of the public LaboratorioLeo page and an early draft section | Current as of Dec 31, 2026 |

**Not included:** the Step 1 pKa scripts, the Step 2.3 build/run scripts, `ferryl_sqd_prep.py`, `inspect_cs.py`, and the READMEs for Step 3c and the sugar–Fe–O₂ run. The methods, settings and results for each are documented in `docs/`, and the scripts above cover the same workflow, so the study can be reproduced from what is here.

## IBM Quantum jobs (ibm_fez)

| System | Job ID | Qubits |
|---|---|---|
| Cu(II)–sugar | dc9hv7i47qes73bjlqc0 | 20 |
| Cu(II)–sugar | dcbbiuko36ts73d5f540 | 32 |
| Cu(II)–sugar | dccm3mahqbjc73acluug | 64 |
| Fe(III)–sugar | dcdientorb1c738sgmv0 | 32 |
| Fe–O₂ | dcdu6o8m0k8s738lnt9g | 24 |
| Fe–O₂ | dce7gllorb1c738tf3n0 | 64 |
| Ferryl + taurine / lysine | dcjsp1ks3rfc73bbgv4g | 24 |

## Environment
- **Chemistry:** Python 3 with `pyscf`, `geometric`, `tblite`, `ase`; `block2` for DMRG.
- **Quantum:** `qiskit`, `qiskit-ibm-runtime`, `qiskit-addon-sqd`, `ffsim`.
- **Rate model and optimization:** `numpy`, `scipy`, `scikit-learn`.
- **Paper:** LaTeX (`article` class, `natbib`, `tikz`, `siunitx`); build with `pdflatex main && bibtex main && pdflatex main && pdflatex main` in `paper/preprint-v2/`, or upload that folder to Overleaf.
- **Runtimes:** the DFT runs took hours to days on 48 vCPUs. The quantum scripts also run locally with `--local`.

**Credentials:** no API keys are stored in this repository. The quantum scripts read IBM credentials saved locally by `QiskitRuntimeService.save_account()`.

## AI assistance
The author designed and directed the study and used AI assistants (Claude, Gemini and IBM Bob, among others) to write and run code, search the literature, check results and draft write-ups. The author reviewed all results and takes responsibility for the content.
