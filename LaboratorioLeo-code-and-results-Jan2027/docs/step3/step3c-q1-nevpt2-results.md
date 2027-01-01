# Step 3c question 1: NEVPT2 verdict on sugar-triggered O₂ activation

**Date:** 14 Dec 2026. Run: `run_step3c_classical.sh`, stage 2 (`sqd_sugar_feo2.py`, classical only) on pka-study. System: [Fe(H₂O)₃(enediolate)(O₂)]⁺ at the two DFT (B3LYP) geometries: geom2S2 (triplet-optimised) and geom2S6 (septet-optimised, d(O–O) 1.303 Å). Spin-pure CASCI + NEVPT2, def2-SVP, one shared active space per geometry. DFT survey: `step3c-stage1-survey-results.md`. Pre-registered outcomes: `step3c-oxygen-activation-to-taurine-plan.md`.

## Results (NEVPT2, relative to the lowest state; kcal/mol)
| Geometry | 2S | NEVPT2 rel. | CASCI rel. | Leading weight | Spin Fe / sugar / O₂ | Electron transfer sugar → O₂ |
|---|---|---|---|---|---|---|
| geom2S2 | 2 | **0.0** | +11.2 | 0.18 | +2.81 / +0.08 / −0.96 | **No** |
| geom2S2 | 4 | +2.6 | +13.5 | 0.30 | +3.15 / +0.10 / +0.67 | No |
| geom2S2 | 6 | +7.1 | +17.2 | 0.97 | +3.79 / +0.14 / +1.98 | No |
| geom2S2 | 0 | +39.0 | +64.2 | 0.11 | 0 | – |
| geom2S6 | 4 | +5.2 | +1.1 | 0.18 | +3.56 / +0.95 / −0.61 | **Yes** |
| geom2S6 | 6 | +5.8 | **0.0** | 0.81 | +3.86 / +0.99 / +1.04 | **Yes** |
| geom2S6 | 2 | +11.5 | +5.0 | 0.07 | +2.83 / −0.44 / −0.47 | Partial |
| geom2S6 | 0 | +48.8 | +52.1 | 0.05 | 0 | – |

(CASCI column relative to the lowest CASCI state, geom2S6 2S=6.)

## Verdict
- **NEVPT2 ground state: triplet at the triplet geometry, with no electron transfer.** The sugar carries no spin, and O₂ is antiferromagnetically coupled to high-spin Fe, the same picture as the water-only complex.
- **The electron-transfer states (sugar radical + superoxide-like O₂) exist but lie 5.2–5.8 kcal/mol higher.** That's above the pre-registered 1.5 kcal/mol threshold. Boltzmann population at 121 °C ≈ 0.1–0.2%.
- **Pre-registered outcome: E (DFT and NEVPT2 disagree), resolved by NEVPT2 to C.** The sugar does not switch O₂ on by itself. O₂ binding is also uphill (ΔE +10.9 kcal/mol, DFT), which makes the complex rarer still.

## Caveat: sensitivity to dynamic correlation
CASCI alone puts the electron-transfer septet lowest by 11 kcal/mol; adding dynamic correlation (NEVPT2) reverses the order by ~17 kcal/mol. The NEVPT2 answer is the better-founded one, but it's sensitive:
- Geometries are DFT-optimised, not NEVPT2-optimised.
- Each geometry has its own active space (comparisons across geometries carry extra uncertainty).
- The quintet at the septet-like geometry family was not DFT-optimised (opt:A_FeEndO2:4 failed).

**Quantum can't settle this.** SQD reproduces CASCI (no dynamic correlation), and CASCI is the level that gives the other answer. A firmer classical check would use a larger active space, NEVPT2 or CASPT2 geometry checks, or the missing quintet geometry.

## Implications for the taurine hypothesis
- **Not supported (at this level):** iron + sugar + O₂ as a direct oxygen-activation route.
- Per pre-registered outcome C:
  - Iron's main role stays **direct sugar oxidation** (Step 2.1).
  - On the oxygen side, the main open question becomes **Fenton chemistry** (Q2), which leans toward ferryl, Fe(IV)=O, over free •OH.
  - Lever ranking: chelation and iron form ahead of oxygen, pending Q2/Q3.
- **Scope follow-up:** restoring ferryl attack on taurine in Q3 is now better justified.
