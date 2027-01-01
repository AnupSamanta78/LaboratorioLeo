# Maillard Step 2 progress log: sugar fragmentation (Step 2.1)

Last updated: 1 December 2026 (Phase 2 running on Google Cloud VM `pka-study`, project `laboratorioleo`)

## Goal of Step 2
- **2.1** How fast copper/iron-primed sugar breaks into reactive fragments (glyoxal, methylglyoxal).
- **2.2** Which nutrients those fragments attack first: lysine vs taurine (plus arginine/cysteine competition).
- **2.3** Combined rate model at retort temperature (121 C), testing levers: chelation, oxygen, phosphate.

## 1. Benchmarks (Step 2.0) - done
See `maillard-step2-benchmarks.md`. Key points:
- No published rate constant was found for taurine + glyoxal/methylglyoxal: the gap Step 2.2 can fill.
- At 121 C (45 min autoclave), Fe(II), not Fe(III), raised sugar-oxidation products (attributed to Fenton chemistry); flagged for a later step.
- Lysine's first reactions with these fragments are fast and reversible; permanent losses are much smaller.

## 2. Compute setup
- CPU quota raised from 12 to 48 vCPU (project-wide and regional); `pka-study` resized to n2-standard-48 (~$2.33/h, us-central1).
- $300 budget alert set. Usage is drawn from the $300 free-trial credit (GPUs are not available on the free trial).
- Method throughout: PySCF + geomeTRIC, B3LYP/def2-SVP, IEF-PCM water; reactant -> scan -> transition-state search -> product -> frequencies; quasi-RRHO free energies; transition-state theory rates at 25 C and 121 C.

## 3. First run (v1) - partly successful
Nine reactions: routes A (sugar -> enediol), B (methylglyoxal route), C (glyoxal route: retro-aldol C2-C3 split) x no metal / Cu(II) / Fe(III).
- **Worked:** C_Fe3 (verified transition state); A_none water-only baseline: 40.0 kcal/mol at 121 C (verified), i.e. uncatalysed enolisation effectively never happens.
- **Failed:**
  - Copper runs crashed (SCF non-convergence aborted optimisations).
  - Design mistake: a single water shuttling protons forced a proton onto the metal-bound oxygen (route A) and effectively created free hydroxide at pH 6.5 (route B). Unusable barriers.
  - No-metal glyoxal scan (to 2.7 A) too short to reach the peak.

## 4. Redesign (v2) - phosphate as catalyst
- Routes A2/B2 use phosphate, present in wet food and known to drive fragment formation:
  - A2: HPO4(2-) removes the sugar's C2-H proton (the rate-limiting step of enolisation).
  - B2: H2PO4(-) protonates the leaving OH as the C3-O3 bond breaks.
- Copper fix: optimisations no longer abort on one slow SCF step; final energies retried with a second-order (Newton) solver.
- No-metal glyoxal scan lengthened to 3.3 A.
- Run split into Phase 1 (no metal, cheap check) and Phase 2 (metals).

## 5. Results so far (barriers at 121 C, kcal/mol)
| Reaction | Barrier | Status |
|---|---|---|
| A_none (water only, v1) | 40.0 | verified; uncatalysed baseline |
| A2_none (phosphate removes C-H) | 8.0 (reaction +6.0) | verified TS; measured from pre-assembled complex |
| B2_none (phosphate-assisted OH loss) | 7.0 (reaction -11.2) | verified TS |
| C_none (glyoxal route, no metal) | no peak; energy rises steadily to +10.3 at 3.3 A | uphill bond pulling apart |
| C_Fe3 (glyoxal route, iron) | 13.9 (reaction -4.1) | verified TS |

Interpretation (preliminary):
- **Iron makes the glyoxal route ~10 kcal/mol easier once bound** (resting-state estimate: >=25 without metal [~14-15 deprotonation from Step 1 pKa 17.2 + >=10 split] vs ~14 with Fe(III) [deprotonation ~free, Step 1 pKa 0.2]), roughly 10,000x faster at 121 C. Supports the hypothesis; the cost of iron binding the sugar is not yet included.
- **Phosphate enables enolisation** (40 -> 8 kcal/mol within the complex): phosphate level/form is a possible process lever.
- **For methylglyoxal, forming the enediolate is the bottleneck;** the final OH loss is easy.
- **Hint of electron transfer to iron** along the C_Fe3 path (Mulliken spin on Fe 4.18 -> 3.89): the oxidation step, candidate for the quantum workflow. A hint only.

Caveats: barriers are measured from pre-assembled complexes, so the report's half-lives and "vs none" column are not real-world rates until the resting-state (pKa) correction is applied. Glyceraldehyde is a small model sugar; implicit water; ~+/-3 kcal/mol uncertainty; the doubly charged phosphate is a known weak spot for the PCM model (A2 reaction energy +6 vs ~+13 expected from pKa values).

## 6. Running now (Phase 2, started 1 Dec 2026)
- C_Cu, A2_Cu, B2_Cu: expected by Thu 3 Dec.
- A2_Fe3, B2_Fe3: first attempt stopped after ~10 h (10-13 min per optimisation step; projected 3-5 days). Restarted 1 Dec evening with looser settings for reactant/scan/product only (LOOSE=1; transition state and frequencies stay strict), 8-point scan, 10 cores each. Expected Thu night to Fri.
- Auto-stop watches all run_reaction.py processes and shuts the VM down when everything finishes.

## 7. Cost (approximate, from ~$300 free-trial credit)
- v1 run (~22 h): ~$52
- Phase 1 + overnight idle (auto-stop bug, ~8 h, ~$19) + morning: ~$30-35
- Phase 2 to 1 Dec evening (~10 h): ~$23
- **Spent: ~$105-110. Projected Step 2.1 total: ~$250.**

## 8. Lessons
- Phase expensive runs behind a cheap check: Phase 1 caught a design flaw for ~$12.
- Metal + phosphate complexes are floppy and slow to optimise; use looser settings for non-critical stages and give fewer jobs more cores.
- Auto-stop must match on `[r]un_...` so the watcher does not find itself.
- Avoid launching the same run twice: duplicate runs overwrite logs (use `grep -a` to read them).

## 9. Open items
- Resting-state correction calculations (pKa-style, small molecules; can run in the workspace at no VM cost).
- Fix report columns (half-life, "vs none") to use resting-state barriers.
- Fe(II)/Fenton route and the sugar-to-metal electron-transfer step (quantum candidate).
- Iron-sugar binding free energy.
- Step 2.2: lysine vs taurine.
- Optional: GPU4PySCF benchmark on the RTX Pro 6000 (free) vs the 48-core VM; A100 requires upgrading to a paid account.
