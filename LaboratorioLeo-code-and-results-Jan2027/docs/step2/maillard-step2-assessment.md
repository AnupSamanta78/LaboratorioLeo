# Maillard Step 2 assessment: what's working and what's not (2 December 2026)

Measured against the original problem: high-heat retort processing destroys taurine (and lysine) in wet dog food, partly through Maillard and oxidation chemistry; the goal is to identify levers that deliver more usable taurine per serving. (Food-side retention only; bioavailability in the dog is a separate question.)

See also: `../step1/maillard-step1-metal-pka-results.md`, `maillard-step2-benchmarks.md`, `maillard-step2-progress.md`.

## What's working

1. **Step-by-step structure.** Each step answers one question and feeds the next. Step 1: Cu(II) and Fe(III) prime the sugar (pKa falls from 17.2 to ~1 and ~0). Step 2.1: once primed, both metals make the glyoxal route (retro-aldol C2-C3 split) much faster. Resting-state estimates: >=25 kcal/mol without metal vs ~16 with Cu(II) and ~14 with Fe(III). A coherent, traceable evidence chain.
2. **Findings point to real levers.**
   - Metals: chelation of Cu and Fe; limiting oxygen (which converts Fe(II) to Fe(III)).
   - Phosphate: switches on the first step of sugar breakdown (enolisation 40 kcal/mol with water alone vs 8 kcal/mol with phosphate, within the complex). A new, testable process variable.
3. **Verification discipline.** Benchmarks first, transition-state checks (one imaginary frequency on the reacting atoms) and automatic flags caught two flawed designs before they produced false conclusions. Failures are documented honestly.
4. **Quantum scoped honestly.** Heavy lifting is classical; quantum is reserved for one intrinsically quantum step (electron transfer from sugar to metal). The Fe spin drop along the C_Fe3 path (4.18 -> 3.89) gives that step a concrete target.

## What's not working, or is at risk

1. **Taurine not yet addressed.** All work so far is upstream (how fragments form). Whether fragments destroy taurine, versus lysine, is Step 2.2. No published rate constants exist for taurine + glyoxal/methylglyoxal, so computation alone cannot validate it.
2. **Weak link to a real can.** Barriers are measured from pre-assembled complexes. Not yet calculated: the cost of Cu/Fe binding the sugar; competition from proteins and phosphate for the metals; whether chelated mineral forms used in pet food block sugar binding. This is where the hypothesis could still fail.
3. **Sugar may not be the main carbonyl source.** Meat-based wet food is low in free sugar. Ribose (from meat nucleotides) and lipid oxidation products are likely major sources of reactive carbonyls, and Fe/Cu strongly catalyse lipid oxidation. If lipid oxidation dominates taurine loss, the sugar pathway is only part of the story. Needs a literature check (scope question, not a reason to stop).
4. **Compute approach too expensive per question.** Step 2.1 alone ~$300+; time estimates repeatedly too low. Full DFT on every scan point is inefficient for floppy metal-phosphate structures. Fix: semi-empirical screening (e.g., GFN2-xTB) for scans, DFT only to refine and verify. Potentially ~10x cheaper; more important as Step 2.2 adds amino acids. GPU4PySCF is a further option (A100 needs a paid account; RTX Pro 6000 has weak double precision but is free to test).
5. **Known gaps in the metal picture.** Iron's effect on the methylglyoxal route (A2_Fe3/B2_Fe3 running; partial B2_Fe3 scan hints iron may block it, consistent with benchmark A4 where iron lowered MGO at pH 7.5, unverified). Fe(II)/oxygen (Fenton) route not modelled, though the 121 C benchmark points to it.
6. **No experimental validation path yet.** A credible paper needs at least one measured anchor, e.g. taurine and lysine loss in a retorted model with and without a chelator. Sources: partner lab, university food science group, or reanalysis of published data.

## Verdict
**On track for the mechanism, behind on the payoff.** The metal -> sugar -> fragment chain is solid groundwork. Main risk: too much time and money upstream while the taurine question waits.

## Suggested priorities
1. Let Step 2.1 finish; run the resting-state (pKa-style) corrections in the workspace at no VM cost.
2. Before Step 2.2: short literature check on lipid oxidation vs sugar as the carbonyl source in retorted meat-based food.
3. Run Step 2.2 (taurine vs lysine, with arginine/cysteine competition) using xTB screening + DFT verification.
4. Begin identifying an experimental partner or dataset for one validation measurement.
