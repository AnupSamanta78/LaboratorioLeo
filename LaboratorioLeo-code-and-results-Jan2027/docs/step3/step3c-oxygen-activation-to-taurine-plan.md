# Step 3c plan: what switches oxygen on, and does it reach taurine?

**Drafted:** 11 December 2026. Anup chose to continue the iron–oxygen path.
- **Builds on:** `step3b-iron-spin-oxygen-plan.md`, `../quantum/quantum-feo2-24q-results.md` and the 64-qubit Fe–O₂ run (`../quantum/quantum-feo2-64q-results.md`, job dce7gllorb1c738tf3n0).
- **Code (stage 1, 12 Dec):** `step3c_survey.py` + `README_step3c.md`: one resumable script for questions 1–3, with a dry run, a calibration benchmark, and automatic VM shutdown at the end.
- **Code (stage 2, question 1, 12 Dec):** `sqd_sugar_feo2.py` + `README_sugar_feo2.md`. Classical (CASCI/NEVPT2) and hybrid SQD for the sugar–Fe–O₂ complex. Three stages: classical (VM), submit (dry run by default), analyze (VM).
- **Run wrapper (12 Dec):** `run_step3c_classical.sh` runs the survey, then NEVPT2 for the sugar complex, then the water-only control (12 orbitals), with one VM shutdown at the end. CPU only; QPU deferred.

## Run status and scope decisions (13 Dec 2026)
- **Compute choice:** complete the study on CPUs now. The QPU stage is deferred; its seeds are saved, so it can be added later without redoing anything. Nighthawk isn't on Anup's IBM Quantum plan; the scripts target Heron (ibm_fez).
- **Funding:** the Google Cloud free credit is used up. Anup chose to fund this run himself (paid billing, ~$2.33/h on n2-standard-48).
- **Started:** 13 Dec, 06:40 ET, on pka-study, in the `qenv` environment. A first launch failed the self-test because the system Python lacks numpy; activating `~/qenv` fixed it.
- **Pace:** much slower than estimated. Iron-cluster optimisations took 66–229 min (estimate ~25). Single points took 30–70 min, because every functional gets its own stability check.
- **Failure and fix:** opt:A_FeEndO2:4 (sugar–Fe–O₂ quintet) aborted on "nuclear gradients not converged". The cause was PySCF's default of aborting an optimisation when one SCF step doesn't converge (the same issue fixed in Step 2 for copper). Fixed mid-run on the VM (13 Dec, 15:14 ET) by passing `assert_convergence=False`. Jobs started afterwards use the fix. The quintet and its two dependents resume on the next run.
- **Scope decision (Anup, 13 Dec):** question 3 is limited to **•OH only**; HO₂•, O₂•⁻ and ferryl attack are dropped. Reasons:
  - •OH is the radical Fenton produces and the most aggressive one.
  - HO₂• and O₂•⁻ are poor C–H abstractors and are unlikely to change the conclusion.
  - The ferryl scans were the slowest block. They can be added later if question 2 points to ferryl.
- **Plan:**
  1. Let the current run finish questions 1 and 2 (the Fenton scans are expected around Monday morning, 14 Dec).
  2. Run `touch step3c/STOP`. The NEVPT2 stages then run and the VM shuts down.
  3. Run question 3 separately: `step3c_survey.py --out step3c_C --parts C --radicals OH --functionals B3LYP,PBE0`. That is 54 jobs: both taurine forms and both lysine forms, scans, verified transition states and rate constants.
- **Revised cost estimate:** ~$70 for questions 1 + 2 + NEVPT2, plus ~$25–30 for the trimmed question 3, so ~$95–100 in total. This is rough; earlier estimates ran low.

## Where we are
- **O₂ bound to iron(II) with only water around it is not activated.** Spin-pure CASCI/NEVPT2 gives a triplet ground state with the quintet and septet within ~0–3 kcal/mol, and spin populations show no electron transfer to O₂.
- **Activation needs a trigger.** In wet food the plausible triggers are an electron donor already shown to bind iron (the sugar enediolate from Step 2.1) and hydrogen peroxide (Fenton chemistry).

## Questions, in order
1. **Sugar-triggered activation.** Fe(II)–O₂ with the sugar enediolate (glyceraldehyde-derived, as in Step 2.1) bound to iron, [Fe(H₂O)₃(enediolate)(O₂)]⁺. Does an electron move from the sugar, through iron, onto O₂, forming Fe(III)-superoxide, and in which spin state?
2. **Fenton.** [Fe(II)(H₂O)₅(H₂O₂)]²⁺ → Fe(III)–OH + •OH, or → Fe(IV)=O + H₂O. Which channel is favoured, with what barrier and in which spin state?
3. **Attack on taurine.** Barriers for H-atom abstraction from taurine's C–H bonds (α to N, α to S) by •OH, against lysine (n-butylamine, as in Step 2.2). Both taurine forms (amine and zwitterion) and both lysine forms (amine and ammonium). Does •OH damage taurine directly, and how does that compare with the carbonyl route? *(Scope narrowed 13 Dec: HO₂•, O₂•⁻ and ferryl dropped; see above.)*
4. **Which route matters most per can:** reaction-rate model (roadmap step 4).

## Pre-registered reading of question 1 (recorded 12 Dec 2026, before any survey or stage-2 results)

**Why it matters for the taurine hypothesis.**
- **What we know:** taurine is lost through Maillard carbonyls (glyoxal, methylglyoxal). Per molecule it is captured ~7.5× more readily than lysine, and the damage becomes permanent within milliseconds at 121 °C (Step 2.2).
- **What question 1 tests:** an upstream driver of those carbonyls. If iron passes an electron from the bound sugar to O₂, it does two things at once:
  - It **oxidises the sugar** (first step toward dicarbonyls such as glucosone and glyoxal; the enediol is required before sugar reacts with O₂, benchmark A1).
  - It **makes superoxide**, which leads via H₂O₂ to Fenton •OH. That can attack taurine directly (question 3) or add carbonyls through lipid oxidation.
- **A benchmark tension it tests:** at 121 °C, Fe(II) rather than Fe(III) raised sugar-oxidation products (benchmark A4, attributed by the authors to oxygen chemistry). Step 1, by contrast, predicted Fe(III) primes the sugar more strongly.

**Criteria (ground state = lowest NEVPT2 state; survey DFT as the first look)**
- **Electron transfer to O₂ (superoxide-like)** requires at least two of these:
  - d(O–O) ≥ 1.27 Å (free O₂ 1.21, superoxide ~1.33)
  - |spin on O₂| 0.7–1.3 with Fe moving toward Fe(III)
  - O₂ charge ≤ −0.5
- **Sugar oxidised:** spin or charge on the sugar shifted by ≥ 0.3 e relative to [Fe(H₂O)₄(enediolate)]⁺.
- **No transfer:** O₂ spin ≈ 2 (parallel) or ≈ −1 with Fe ≈ +3 in the coupled triplet, as in the water-only complex (Fe +2.87 / O₂ −0.99), with d(O–O) < 1.25 Å and sugar spin < 0.15.
- **Thermally relevant:** the activated state is the ground state, or lies within ~1.5 kcal/mol of it (about 2 kT at 121 °C). A state higher than that counts as "possible but minor".
- **Does O₂ bind at all:** ΔG(121 °C) for O₂ replacing a water. If it is strongly positive (> +5 kcal/mol), the complex is rare and activation through it is minor even if electron transfer occurs.

**Outcomes and what each means**

| Outcome | Meaning for the hypothesis | Lever it points to | Next step |
|---|---|---|---|
| **A. Electron transfer in the ground state, and O₂ binding not strongly uphill** | Iron + sugar + oxygen together switch on oxidation that feeds both the carbonyl route and the radical route. Supports oxygen as a direct driver of taurine loss, and explains the Fe(II) effect at retort temperature (A4). | Lower oxygen (deaeration, headspace) first; chelation; antioxidants | Fenton (Q2) and radical attack (Q3) gain weight; feed into the rate model with O₂ as a variable |
| **B. Electron transfer only in an excited state within ~1.5 kcal/mol, or partial transfer (one criterion met)** | Activation is thermally reachable during retorting but not dominant. Partial support for the oxygen route. | Oxygen and chelation both matter; neither dominates on this evidence | Check the sensitivity to sugar model and geometry; rate model with a Boltzmann-weighted fraction |
| **C. No transfer (water-only picture holds)** | The sugar does not switch O₂ on by itself. O₂ activation needs another trigger (H₂O₂/Fenton). Iron's main role stays direct Fe(III) sugar oxidation (Step 2.1). The A4 Fe(II) effect must come from elsewhere. | Chelation and iron form ahead of oxygen | Fenton and lipid oxidation become the main oxygen-side questions |
| **D. O₂ binding strongly uphill (> +5 kcal/mol), whatever the electron picture** | The complex is too rare to matter, even if it activates O₂. | As C | Look at other binding modes or sugars before drawing conclusions |
| **E. DFT and NEVPT2 disagree on the ground state or the electron picture** | The DFT survey can't be trusted for this question; NEVPT2 decides. This is where the quantum run is most useful. | — | Stage 2 with the QPU: SQD spin populations as an independent check |

**What the quantum run can and can't add (fixed in advance)**
- **Null control passes and SQD reproduces the CASCI spin picture** → workflow claim only: "hardware samples carried real signal for the sugar–iron–oxygen spin coupling at 28 qubits."
- **Null control fails** → no quantum claim. The chemistry answer stands on CASCI/NEVPT2.
- **In neither case** are SQD energies or gaps quoted as chemistry, or speed/advantage claims made.

**Limits on any conclusion**
- This is a mechanism, not a measured loss. How much taurine is lost per can needs the rate model (step 4) with concentrations, and a lab measurement remains the decisive anchor.
- Food-side retention only, not bioavailability.
- One sugar model, gas-phase cluster.

## Stage 1 design as built (`step3c_survey.py`)
- **Q1:** [Fe(H₂O)₃(enediolate)(O₂)]⁺ (2S = 0, 2, 4, 6; broken-symmetry guesses for 2S = 0, 2), the water-only control [Fe(H₂O)₅(O₂)]²⁺ recomputed the same way, and [Fe(H₂O)₄(enediolate)]⁺ + O₂ for the O₂-for-water exchange ΔG. Readout: d(O–O), spin and charge on Fe / O₂ / sugar.
- **Q2:** all Fenton endpoints in all spin states, a relaxed O–O scan (Fe(III)–OH + •OH), then a scan of •OH taking the H from Fe(III)–OH (→ Fe(IV)=O + H₂O).
- **Q3 (as now scoped):** taurine in both forms, amine and zwitterion (the zwitterion dominates at food pH), both C–H sites; n-butylamine and n-butylammonium; attacker •OH. Outputs: reaction energies (B3LYP and PBE0), relaxed O···H scans, and a TS search with frequency verification, giving ΔG‡ and k at 121 °C.
- **Modelling choices:** iron clusters are optimised in the gas phase (as in 3b, for the correlated follow-up) and get PCM single points; small molecules are optimised in PCM water. Enediolate binds through O1⁻ and O2–H, with O₂ trans to the alkoxide.

## Where quantum fits (assessed 12 Dec)
- **Best candidate: Q1, the sugar–Fe–O₂ complex.** If the sugar activates O₂, the spin coupling involves three partners (Fe, O₂ and the sugar), which a single determinant cannot represent. It extends the one system where quantum has already shown signal (Fe–O₂; the 32-qubit Fe(III)–sugar run reproduced the sugar → iron electron transfer).
- **Possible: Q2, the Fenton O–O cleavage TS** (a radical-pair character). Only if the survey flags it, and only with the null control at several subspace sizes, because barriers can agree by error cancellation.
- **Not a candidate:** taurine/lysine + •OH (single-reference; a higher-level classical check such as coupled cluster is the right tool there).
- **Deferred (13 Dec):** all QPU work. The study completes on CPUs first.

## Stage 2 design for Q1 (`sqd_sugar_feo2.py`)
- **Geometries:** the two lowest survey spin states, re-using the survey wavefunction so the same broken-symmetry state is kept.
- **Active space:** one per geometry, shared by all spin states, from natural orbitals: Fe 3d + O₂ π/π\* + ≥2 sugar orbitals. Default 14 orbitals = 28 qubits.
- **Classical:** spin-pure CASCI (2S = 0, 2, 4, 6) and NEVPT2 (the chemistry answer).
  - CASCI keeps only a converged root with the right ⟨S²⟩. A first full-size test stalled on a mixed triplet/quintet vector, so the step now retries with more roots and different spin penalties.
  - States that can't be made spin-pure are excluded from circuits.
- **Quantum (deferred):**
  - Circuits: LUCJ (1 layer, seeded from UCCSD), 4 circuits × 20,000 shots, DD + twirling, QPU-time cap 3× the estimate.
  - Analysis: SQD with the spin fixed, against exact CASCI. The null control is random bitstrings at an equal or larger subspace, and both SQD states must be spin-pure for the comparison to count.
  - Readout: spin populations on Fe / O₂ / sugar from the QPU-derived state.
- **Workspace tests (12 Dec, survey starting structure, not optimised):**
  - The active space came out as 12 electrons in 14 orbitals: 2 sugar donors, 2 Fe–O₂ magnetic pairs (occupations 1.58/0.42 and 1.25/0.75), and 2 singly occupied Fe 3d.
  - Transpiled for ibm_fez: 29 qubits, 586 two-qubit gates, ~7 s QPU per circuit.
  - A 10-orbital subset gave the triplet lowest, quintet +3.1, septet +8.4 kcal/mol, with triplet spins Fe +2.79 / O₂ −0.93 / sugar +0.07. That's the water-only picture, with no electron transfer, but on an unoptimised structure: not a result.

## Methods (the same discipline as Steps 2–3b)
- **Classical first:** DFT survey of spin states with 5 functionals and ⟨S²⟩ checks (as in `fe_spin_states.py`); transition states for questions 2–3 with verified imaginary modes.
- **Correlated check where DFT disagrees or is broken-symmetry:** spin-pure CASCI + NEVPT2 in a shared active space.
- **Quantum only where it earns its place:** 24–28-qubit SQD (fair null control at several shortlist sizes), then the trimmed-circuit 64-qubit version if the core is strongly coupled.
- **Taurine abstraction steps are probably single-reference** (closed-shell taurine + radical), so classical DFT is expected to suffice there.

## Budget
- **VM:** see "Run status and scope decisions" above (~$95–100 total, self-funded). Questions 1 + 2 + NEVPT2 ≈ $70; trimmed question 3 ≈ $25–30.
- **QPU:** deferred. ~1.6 RU remain (11 Dec, after the 64-qubit run); ~0.4–0.6 RU per flagged system if used later.

## Honest limits
- Gas-phase clusters with a few waters; no full food matrix.
- One sugar model (glyceraldehyde enediolate).
- Question 3 covers •OH only; HO₂•, O₂•⁻ and ferryl attack on taurine aren't computed.
- At 28 qubits exact CASCI exists: quantum validates and adjudicates, it doesn't beat classical computing. No SQD energies as chemistry, no advantage claims.
- Radical concentrations in the can are unknown: barriers rank pathways, the rate model needs concentration inputs, and a lab measurement remains the decisive anchor.
