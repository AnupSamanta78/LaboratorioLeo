# LaboratorioLeo: public results (Maillard pathway, Steps 2.1–2.2, quantum ladder)

*Last updated: 8 December 2026. These are computational predictions, not laboratory measurements. Steps 2.1 and 2.2 are complete, and the 32-qubit quantum run is validated against the exact answer.*

## In plain language

Wet dog food is sealed in a can and heated to about 121 °C to make it safe. That heat starts the **Maillard reaction**, the same chemistry that browns toast. In the process, sugars break into small, very reactive fragments called **glyoxal** and **methylglyoxal**. These fragments can attach to nutrients and damage them. Lysine, an essential amino acid, is a known target. LaboratorioLeo is asking whether **taurine**, a nutrient important for dogs' hearts, is also a target.

### Step 2.1: how the reactive fragments form (complete)

Using computer simulations of the molecules involved, including a run on an IBM quantum computer, we found:

1. **Traces of copper and iron make sugars break into glyoxal far faster.** At canning temperature, the predicted speed-up is roughly 10,000 to 100,000 times. Copper and iron are added to dog food as essential minerals, so the form they're added in may matter.
2. **The metals do this by pulling an electron from the sugar.** This oxidation is the starting point of the damage. Three different calculation methods agree on it.
3. **Sugar breakdown needs help from another ingredient.** On its own the reaction barely runs. Phosphate, a common wet-food ingredient, makes it run easily.
4. **A quantum computer reproduced the key result.** A 20-qubit calculation on IBM's `ibm_fez` processor matched the exact answer. This shows the method works and can be scaled up. It is not yet a case where the quantum computer beats a classical one.

### Step 2.2: do the fragments hit taurine? (complete)

5. **Taurine reacts with the fragments just as readily as lysine does.** Both grab methylglyoxal and glyoxal instantly. Both can go on to form stable, damaged end products.
6. **Taurine is more often "ready to react."** At canning temperature and the pH of canned food, about 21% of taurine molecules are in their reactive form, against about 3% of lysine. So **per molecule, taurine is roughly 7–8 times more likely to be hit**.
7. **Phosphate makes the next steps fast for both.** After the first hit, two more steps turn it into permanent damage: a "lock-in" step, then a final rearrangement that cannot be undone. With phosphate present, both take a small fraction of a second, for taurine and lysine alike. We verified every one of these steps with detailed calculations, and taurine's are no slower than lysine's; if anything they are slightly faster.
8. **What this adds up to:** in a retorted can, **the share of taurine that gets permanently damaged is estimated at about 7–8 times the share of lysine damaged** (a conservative estimate). Lysine is far more abundant in the food, so in absolute amounts lysine still takes more hits. But taurine starts from a much smaller supply, so proportionally it is hit harder.

**What this means:** these results point to ingredient choices that could reduce nutrient damage, and they all need to be tested in the lab:
- the form of the copper and iron minerals (for example, bound forms that keep the metal away from sugars);
- the amount of oxygen left in the can;
- the type and amount of phosphate;
- antioxidants.

They also predict a new marker, **N-carboxyethyl-taurine**: the permanent product of the damage, which has not been reported before and could be measured in canned food to test the prediction directly.

**What this does not show:** how much taurine any particular food loses, or anything about the health of dogs eating it. The study covers chemistry inside the can only. It does not yet give absolute percentages lost per can; that needs the reaction-rate model, the next step on the roadmap.

---

## Technical summary: Step 2.1 (complete)

**Question.** After Cu(II) or Fe(III) has primed a sugar, how readily does it break into glyoxal and methylglyoxal under retort conditions?

**Model and method**
- **Model sugar:** glyceraldehyde. In meat, triose fragmentation supplies about half of methylglyoxal.
- **Level of theory:** DFT, B3LYP/def2-SVP, with density fitting and IEF-PCM water (PySCF + geomeTRIC).
- **Workflow:** relaxed scan → transition-state (TS) search with an analytic PCM Hessian → frequencies → quasi-RRHO free energies at 121 °C → transition-state theory rates.
- **Verified TS:** exactly one imaginary frequency, with the motion on the reacting atoms.

**Verified results** (free-energy barriers at 121 °C, kcal/mol)

| Reaction | No metal | Cu(II) | Fe(III) |
|---|---|---|---|
| Glyoxal route (retro-aldol C2–C3 split) | ≥ 25 (resting state; no TS, energy rises steadily) | **16.2** | **13.9** |
| Enolisation, water only | **40.0** | – | – |
| Enolisation, catalysed by HPO₄²⁻ | **8.0** | – | – |
| OH loss toward the methylglyoxal enol (H₂PO₄⁻-assisted) | **7.0** | – | – |

- **Resting-state view:** about 16 (Cu) and 14 (Fe) versus ≥ 25 with no metal. That is 9–11 kcal/mol lower, or roughly 10⁴–10⁵× faster at 121 °C.
- This excludes the free energy of the metal binding the sugar, which has not been calculated.

**Electron transfer.** Along the copper glyoxal route, the Mulliken spin on Cu falls from 0.58 to 0.16 (reactant → product). The unpaired electron moves onto the sugar, so the sugar is oxidised.

**Quantum validation (C_Cu)**
- **Active space:** 9 electrons in 10 orbitals (20 qubits), from UKS natural orbitals.
- **Method:** sample-based quantum diagonalization (SQD; qiskit-addon-sqd) with an LUCJ circuit, compared with exact CASCI.
- **Run:** IBM `ibm_fez`, job `dc9hv7i47qes73bjlqc0`, 20,000 shots per structure.

| | Exact (CASCI) | SQD on ibm_fez | Error |
|---|---|---|---|
| Reactant energy (Ha) | −2131.277743 | −2131.277708 | 0.04 mHa |
| TS energy (Ha) | −2131.221320 | −2131.221286 | 0.03 mHa |
| Spin on Cu / sugar at the TS | 0.09 / 0.89 | 0.09 / 0.89 | – |

- **Multireference character:** moderate (0.11 for the reactant, 0.19 for the TS), so the DFT barrier is supported.
- At 20 qubits this is a **validation of the workflow, not quantum advantage**.

**Limitations**
- Glyceraldehyde is a small model sugar.
- Water is treated implicitly.
- Uncertainty is about ±3 kcal/mol, and higher for charged iron complexes.
- Barriers are measured from pre-assembled complexes.
- Not modelled: the Fe(II)/O₂ (Fenton) chemistry, and lipid oxidation, which is a second source of these fragments.
- Several metal–phosphate values are **not yet verified** and are not reported here.

---

## Technical summary: Step 2.2 (complete)

**Question.** Once glyoxal (GO), methylglyoxal (MGO) or malondialdehyde (MDA) forms, does it attack taurine as well as lysine, and is the damage permanent?

**Models**
- **Taurine:** taurine itself (H₂N–CH₂CH₂–SO₃⁻).
- **Lysine:** n-butylamine, as a model of the ε-amine side chain.
- Arginine and cysteine were screened as competitors, but these models are not yet reliable, so they are not reported.

### A. Screening (`step2_2/screening/`)

Method: GFN2-xTB with ALPB water (tblite + ASE). This level is for comparing taurine with lysine, not for absolute values.

- **First bond (`screen_xtb.py`, `screen_v2.py`):** the amine adds to GO and MGO essentially without a barrier, for both taurine and lysine. This matches the fast, reversible lysine loss seen in experiments. Addition to the MDA enol is thermoneutral (about 0 to +1.5 kcal/mol), so it is reversible.
- **Path to permanent products (`thermo_paths.py`):** free energies at 121 °C relative to the free amine plus fragment, in kcal/mol.

| Fragment | Amine | First adduct | Imine/enaminal + H₂O | Permanent product |
|---|---|---|---|---|
| GO | taurine | −25.0 | −26.1 | −47.4 (N-carboxymethyl-taurine) |
| GO | lysine | −23.3 | −22.9 | −47.9 (CML analogue) |
| MGO | taurine | −24.5 | −24.1 | −38.1 (N-carboxyethyl-taurine) |
| MGO | lysine | −21.4 | −20.0 | −36.3 (CEL analogue) |
| MDA | taurine | −7.7 | −19.0 (enaminal) | – |
| MDA | lysine | −2.8 | −17.8 (enaminal) | – |

  - Taurine forms the same adducts as lysine, equally or slightly more favourably. The end products are strongly downhill for both, so they are permanent once formed.
  - **Calibration:** taurine's MDA enaminal is strongly favoured, consistent with the taurine–MDA adducts reported in the literature.
  - xTB makes the first adducts too stable in absolute terms; experiments show they are reversible.
- **Uncatalysed water loss (`dehydration_scan.py`):** barriers of 21–41 kcal/mol (electronic, from concerted scans). This step needs a catalyst in food, which motivated the DFT pilot.

### B. Correcting for real food

| Input | Value | Source |
|---|---|---|
| Total lysine, canned adult dog food | 24.2 g/kg DM (range 16.3–32.8) | van Rooijen et al. 2014, *J. Nutr. Sci.* 3:e35 |
| Taurine in dog foods | about 0.05–0.20% DM | *Transl. Anim. Sci.* txaa141 (2020); FDA CVM (2018); AAFCO cat profile |
| pH of retorted canned pet food | 6.53–6.66 | Hagen-Plantinga et al. 2017, *J. Nutr. Sci.* 6:e23 |
| Ionization enthalpy (temperature shift of pKa) | methylamine 55.34 kJ/mol; glycine amine 44.2 kJ/mol (taurine proxy) | Goldberg et al. 2002, *J. Phys. Chem. Ref. Data* 31:231 |

The calculation uses van 't Hoff with pH held at 6.6:

| | Taurine pKa | Lysine pKa | Reactive (neutral) fraction, taurine / lysine | Per-molecule ratio |
|---|---|---|---|---|
| 25 °C | 9.06 | 10.50 | 0.0035 / 0.00013 | 27.5× |
| 121 °C | 7.17 | 8.14 | 0.21 / 0.028 | **7.5×** |

Lysine is 10–40× more abundant than taurine. So taurine captures about 0.2–0.7 carbonyls for every one lysine captures.

### C. DFT pilot (`step2_2/pilot/`)

**Reaction:** H₂PO₄⁻-catalysed water loss from the MGO carbinolamine to the imine.

**Method:** B3LYP/def2-SVP with IEF-PCM water. Both transition states are verified.

| | ΔG‡ 25 °C | ΔG‡ 121 °C | ΔG rxn 121 °C | TS check | Half-life at 121 °C |
|---|---|---|---|---|---|
| Taurine (charge −2) | 17.4 | **17.6** | −1.0 | 677i cm⁻¹, 94% on reacting atoms | ~0.5 ms |
| Lysine model (charge −1) | 18.4 | **18.5** | +0.9 | 280i cm⁻¹, 80% on reacting atoms | ~1.5 ms |

- **Phosphate makes the step fast for both amines.** The catalysed barrier is about 18 kcal/mol, against 35–41 uncatalysed (xTB).
- **Taurine's step is not slower than lysine's.** The −1.0 kcal/mol gap (about 3.5× faster) is within method uncertainty, especially as the two complexes carry different charges. The conservative reading is "comparable."

### D. The permanent step (`step2_2/permanent_step/`)

**Reaction:** the H₂PO₄⁻-assisted 1,2-hydride shift (intramolecular Cannizzaro) from the hydrated ketimine to the N-carboxyethyl product. This is the accepted route to the lysine marker CEL.

**Method:** the same as the pilot. Both transition states are verified, with the hydride caught midway between the two carbons.

| | ΔG‡ 25 °C | ΔG‡ 121 °C | ΔG rxn 121 °C | TS check | Half-life at 121 °C |
|---|---|---|---|---|---|
| Taurine → N-carboxyethyl-taurine | 19.5 | **19.5** | −13.4 | 953i cm⁻¹, 98% on H/C/C; H–C 1.53 / 1.35 Å | ~6 ms |
| Lysine model → CEL analogue | 21.8 | **21.6** | −22.5 | 1023i cm⁻¹, 95%; H–C 1.51 / 1.37 Å | ~80 ms |

- **Both reactions are strongly downhill,** so the damage is irreversible for both.
- **Both happen in a fraction of a second,** against a retort hold of 30–90 minutes.
- **Taurine's step is about 14× faster** (−2.1 kcal/mol). That is within method uncertainty, so the conservative reading is "at least as fast."
- **Method note:** the first taurine run found the proton hand-off (5.0 kcal/mol), not the hydride shift. A targeted follow-up scanned only the hydride and found the true transition state, so taurine and lysine are compared like for like. Both runs are in the folder.

### Combined estimate

Per molecule, taurine is **7.5× more likely to be hit**, and its lock-in and permanent steps are no slower than lysine's. Together, these give:

**the share of taurine permanently damaged ≈ 7–8× the share of lysine damaged during retorting** (conservative).

If taurine's faster follow-up steps (3.5× and 14×) are real, the factor would be higher.

**Caveats**
- **N-carboxyethyl-taurine and N-carboxymethyl-taurine:** a targeted search found no published report of either. If they form in retorted food, they would be new, measurable markers (LC-MS) of taurine damage.
- **Corrections:** the pH inside the can at 121 °C is assumed, and glycine stands in for taurine's pKa temperature shift.
- **Food data:** taurine levels come largely from dry diets.
- **Lysine in protein:** the model assumes all lysine is accessible, and it ignores lysine already blocked by sugars (Amadori products).
- **Not yet covered:** the glyoxal route at DFT level, and proper models for arginine and cysteine.

---

## Quantum ladder: 32 qubits on ibm_fez (7 December 2026)

The same copper step as the 20-qubit validation, with the active space widened from 9 electrons in 10 orbitals to **15 electrons in 16 orbitals (32 qubits)**.

**Run details**
- **Job:** IBM `ibm_fez`, job `dcbbiuko36ts73d5f540`.
- **Circuits:** two (reactant and transition state), 10,000 shots each.
- **Size after transpiling:** depth about 470–490, with 832–885 two-qubit gates.
- **Analysis:** SQD.

**Accuracy against the exact answer** (CASCI, about 1.5 × 10⁸ determinants)

| | Exact (Ha) | SQD from ibm_fez (Ha) | Error |
|---|---|---|---|
| Reactant | −2131.325671 | −2131.323186 | 2.48 mHa |
| Transition state | −2131.274120 | −2131.271278 | 2.84 mHa |
| Barrier (TS − R) | 32.3 kcal/mol | 32.6 kcal/mol | **0.3 kcal/mol** |

**Where the unpaired electron sits (spin population)**

| | Exact: on Cu / on sugar | QPU-derived: on Cu / on sugar |
|---|---|---|
| Reactant | 0.75 / 0.21 | 0.75 / 0.21 |
| Transition state | 0.18 / 0.80 | 0.17 / 0.81 |

- **The QPU-derived barrier is within 0.3 kcal/mol of the exact value,** well inside chemical accuracy (1 kcal/mol).
- **The spin populations match to within 0.01.** The electron transfer from sugar to copper (sugar oxidation) holds in a model 60% larger than the 20-qubit one.
- **Absolute errors grew** from about 0.04 mHa at 20 qubits to about 2.5–2.8 mHa at 32 qubits, as expected for a space about 3,000× larger. They cancel in the barrier.
- **Multireference character is moderate** (reactant 0.13, TS 0.17), which supports the DFT barrier.
- **Framing:** the exact answer is still classically computable at 32 qubits, as this check shows. This run **validates** the workflow at a larger size; it is not quantum advantage.

---

## Reproduce

| Folder | Contents |
|---|---|
| `step2_1/` | DFT of the sugar-fragmentation routes |
| `sqd_quantum/` | The 20-qubit quantum (SQD) calculation |
| `step2_2/screening/` | xTB screening scripts and their JSON outputs |
| `step2_2/pilot/` | Step 2.2 DFT pilot: the lock-in step (`build_pilot.py`, `run_pilot.sh`, `report_pilot.py`) |
| `step2_2/permanent_step/` | Step 2.2 permanent step: the hydride shift (`build_cel.py`, `run_cel.sh`, `report_cel.py`; taurine follow-up `hydride_tau.py`, `report_hydride.py`) |
| `sqd_quantum/sqd_cu_32q.py` | 32-qubit quantum run (see `README_32q.md`) |

- **Software:** PySCF, geomeTRIC, tblite, ASE, RDKit, qiskit, qiskit-ibm-runtime, qiskit-addon-sqd, ffsim.
- **Hardware used:** Google Cloud n2-standard-48; IBM Quantum Open Plan.

## Key references
- Triose-phosphate origin of methylglyoxal in heated pork: *J. Agric. Food Chem.*, doi:10.1021/acs.jafc.1c06835
- Taurine as a scavenger of malondialdehyde: *Free Radic. Res.* 2013, doi:10.3109/10715762.2013.792926
- CML/CEL formation from free lysine with GO/MGO in phosphate buffer: *Int. J. Mol. Sci.* 2022, 23:3446
- Mechanisms of the CML/CEL reaction cascades: *J. Agric. Food Chem.* 2018, PMID 29436827
- Lysine in canned dog foods: van Rooijen et al. 2014, *J. Nutr. Sci.* 3:e35
- pH of retorted canned pet food: Hagen-Plantinga et al. 2017, *J. Nutr. Sci.* 6:e23
- Ionization enthalpies: Goldberg, Kishore & Lennen 2002, *J. Phys. Chem. Ref. Data* 31:231
- Effect of a canned wet diet on plasma AGEs in dogs: *J. Anim. Physiol. Anim. Nutr.* 2024, PMID 38279966

## How to cite
LaboratorioLeo (2026). *Maillard chemistry in retorted wet dog food: metal-catalysed sugar fragmentation and permanent taurine vs lysine damage (Steps 2.1–2.2).* https://github.com/AnupSamanta78/LaboratorioLeo

*Independent research. Not affiliated with any pet-food manufacturer.*
