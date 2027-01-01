# Step 3c question 3: run plan (ferryl restored, food-pH forms)

**Decided:** 14 Dec 2026 (Anup). Updates the 13 Dec scope in `step3c-oxygen-activation-to-taurine-plan.md`.

## Scope change and why
- **13 Dec:** Q3 limited to •OH only. Ferryl dropped *unless Q2 pointed to ferryl*.
- **14 Dec:** Q2 (`step3c-stage1-survey-results.md`) leans toward ferryl:
  - Fe(II)–H₂O₂ → Fe(IV)=O + H₂O: ΔG(121 °C) −0.6 kcal/mol (wide functional spread)
  - → Fe(III)–OH + free •OH: +9.5
  - Rebound •OH → ferryl: −10.1
- Q1 resolved to outcome C (no sugar-triggered O₂ activation; `step3c-q1-nevpt2-results.md`), so Fenton/ferryl is the main remaining oxygen-side route.
- **Ferryl restored**, on the forms that dominate at food pH only:
  - Taurine zwitterion (C–N and C–S sites)
  - Lysine model as butylammonium (C–N)
  - Amine forms can be added later (the folder is resumable).
- HO₂• and O₂•⁻ stay dropped.

## Run (pka-study, folder `~/step3c`, reuses 32 finished jobs)
- **Pass 1:** `--radicals OH,ferryl --substrates taurine_zw,butylammonium --functionals B3LYP,PBE0 --no-shutdown`
- **Pass 2:** `--radicals OH --substrates taurine_anion,butylamine --functionals B3LYP,PBE0`, then automatic shutdown.
- **What it computes:**
  - Ferryl: scans only (script default `--ts C`), quintet ferryl only.
  - •OH: scans plus verified transition states and rate constants.
- **Cost:** the script's own estimate (all forms) was 66 worker-hours (~$39). Realistic, given past runs at 1.6–2.9× their estimates: ~20–29 h wall, ~$45–70. Step 3c spend before this run: ~$75.

## Water-only control at the same level (NEVPT2, 14 Dec)
- **Triplet geometry:** triplet 0.0, quintet +0.8, septet +2.1 kcal/mol.
- **Septet geometry:** +6.2 / +5.9 / +5.6.
- No O₂ activation at either geometry. Agrees with Step 3b (0 / +1.1 / +2.7).
- **Contrast with the sugar complex:** at the septet geometry the sugar complex shows a sugar → O₂ electron transfer, and the control doesn't. So the sugar can push an electron onto O₂, but only ~5 kcal/mol above the ground state, too high to matter at 121 °C.

## What ferryl can and can't settle
- **Answers:** whether Fenton chemistry's likely oxidant attacks taurine directly, compared with lysine, for the forms present in the can.
- **Doesn't answer:**
  - Absolute rates of ferryl attack (scan barriers only, no verified TS).
  - Radical or ferryl concentrations in the can (rate model and lab measurement needed).
