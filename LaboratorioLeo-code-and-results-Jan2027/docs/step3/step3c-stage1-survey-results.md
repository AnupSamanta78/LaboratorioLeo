# Step 3c stage 1: DFT survey results (preliminary)

**Source:** `~/step3c/summary.md` on pka-study, generated 2026-12-14 13:01 UTC by step3c_survey.py 1.0. Level of theory: B3LYP/def2-SVP; iron clusters optimised in gas phase with PCM single points; 5 functionals. Plan and pre-registered outcomes: `step3c-oxygen-activation-to-taurine-plan.md`.
**Status:** NEVPT2 (the deciding check for Q1) was still running when these were read. The run was stopped gracefully on 14 Dec, and HO₂•/O₂•⁻ jobs were ended (out of scope). Jobs: 69 ok, 4 failed (the quintet crash plus 3 jobs ended on purpose), 81 not run.

## Q1: does the sugar switch O₂ on?
- **Control [Fe(H₂O)₅(O₂)]²⁺:** triplet ground state for all 5 functionals; septet +1.1–3.0; d(O–O) 1.200 Å; O₂ spin −1.96. Not activated. This reproduces Step 3b.
- **[Fe(H₂O)₃(enediolate)(O₂)]⁺:** the **septet is lowest for all 5 functionals** (triplet +2.9 to +7.3; singlet +15 to +22; quintet not computed).
  - Septet: d(O–O) 1.303 Å, spin Fe +3.92 / O₂ +1.18 / sugar +0.79, O₂ charge −0.46.
  - Reading: about one electron moved from the **sugar to O₂** (superoxide-like O₂ plus a sugar radical). Iron stays high-spin Fe(II) (spin +3.9, unchanged from the control), so it acts as the meeting point and does not change its own oxidation state.
- **Against the pre-registered criteria:** d(O–O) ≥ 1.27 ✓; |spin O₂| 0.7–1.3 ✓ (but Fe does not move toward Fe(III)); O₂ charge ≤ −0.5 ✗ (−0.46, narrowly); sugar oxidised (spin shift ≥ 0.3 vs [Fe(H₂O)₄(enediolate)]⁺ at +0.14) ✓.
- **O₂ binding:** O₂ replacing a water costs ΔE = +10.9 kcal/mol (B3LYP-PCM). ΔG is not available yet (the frequency job was skipped because the quintet failed). If ΔG stays above +5, **outcome D** applies: the complex is too rare to matter even though it activates O₂.
- **Caveats:** the septet optimisation hit the step limit (soft); the quintet is missing; the system is flagged for CASCI/NEVPT2 (states within 5 kcal/mol; broken-symmetry triplet).
- **Provisional reading:** between **A** (activation in the ground state) and **D** (binding too uphill). Await NEVPT2 and binding ΔG.

## Q2: Fenton channels from [Fe(II)(H₂O)₅(H₂O₂)]²⁺ (quintet ground)
| Reaction | ΔG 121 °C (B3LYP-PCM) | ΔE range, 5 functionals (gas) |
|---|---|---|
| Ch1: → Fe(III)–OH + free •OH | +9.5 | 28.5 to 35.5 |
| Ch2: → Fe(IV)=O (ferryl) + H₂O | −0.6 | 0.8 to 35.4 |
| Rebound: Fe(III)–OH + •OH → Fe(IV)=O + H₂O | −10.1 | −27.7 to 0.0 |

- Scan B1 (O–O breaking): maximum +16.6 kcal/mol at 1.84 Å; endpoint +10.8 (gas, electronic).
- Scan B2 (•OH takes H from Fe–OH): maximum +15.3 at 1.30 Å; endpoint −16.8.
- **Reading:** at the DFT level, releasing free •OH is uphill. The ferryl is the thermodynamically favoured product, and any •OH formed next to iron would tend to convert to ferryl. The functional spread for Ch2 is very large, so this is not decisive.
- **Scope implication:** the 13 Dec decision dropped ferryl attack on taurine "unless Q2 points to ferryl". Q2 now leans toward ferryl, so revisit this decision.

## Q3: H-atom abstraction from taurine (scan estimates only; no verified TS yet; no lysine yet)
| Taurine form | Site | Radical | Scan barrier (kcal/mol, electronic, vs separated reactants) |
|---|---|---|---|
| amine | C–N | •OH | −9.4 (effectively barrierless) |
| amine | C–N | HO₂• | 5.0 |
| amine | C–N | O₂•⁻ | 30.3 |
| amine | C–S | •OH | 14.1 |
| amine | C–S | O₂•⁻ | 24.4 (edge of scan) |
| zwitterion | C–N | •OH | 20.1 |

- **Reading:** •OH strips an H from the C–N site of the neutral amine form readily. The zwitterion, the dominant form at food pH, is much more resistant at that site, consistent with the protonated amine deactivating the neighbouring C–H. O₂•⁻ is a poor attacker (supports dropping it).
- **Caution:** •OH barriers of 14–20 kcal/mol look high for a radical that reacts with most organic molecules very fast. Treat them as upper-bound scan values until TSs are verified. The zwitterion C–S •OH scan was still running.

## Next
1. NEVPT2 for the sugar–Fe–O₂ complex and the water-only control (running 14 Dec).
2. Rerun the quintet `opt:A_FeEndO2:4` (fix in place) plus its frequency job → O₂ binding ΔG.
3. Q3 run: •OH on both lysine models, TS verification for taurine and lysine, reusing the finished taurine scans.
4. Decide whether to restore ferryl attack on taurine (Q2 leans toward ferryl).
