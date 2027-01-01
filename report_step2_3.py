"""LaboratorioLeo Step 2.3 report: taurine vs lysine reacting directly with a sugar (Schiff base, Amadori).
Plus what it implies for in-can taurine loss, calibrated to measured fructoselysine in canned pet foods."""
import json
import math
import os

R = 1.987204e-3
T = 394.15
NEUTRAL_RATIO = 0.21 / 0.028        # reactive (neutral) amine fraction, taurine vs lysine, 121 C, pH 6.6 (Step 2.2)
FL_SHARE = (0.073, 0.035, 0.15)     # lysine present as fructoselysine in canned pet foods: median, 5%, 95%
                                    # (van Rooijen et al. 2014: 4534 mg FL/kg DM; Step 4 v0 lysine assumptions)
STEPS = {"E1": "Schiff-base formation (water loss)", "E2": "Amadori rearrangement (C2-H removal)"}


def load(n):
    f = f"results/{n}.json"
    return json.load(open(f)) if os.path.exists(f) else None


def barrier(d):
    """(dG_dagger at 121 C, verified?) - falls back to the electronic scan barrier if the TS check failed."""
    im = sorted(d.get("ts_imag_cm") or [], reverse=True)
    # one clear reactive mode; extra soft modes below 100i (loose phosphate complexes) are tolerated and flagged
    ok = bool(im) and im[0] >= 300 and all(v < 100 for v in im[1:]) and (d.get("ts_mode_on_driven_atoms") or 0) > 0.3
    if ok:
        return d["G"][str(T)]["dG_dagger_kcal"], True
    return d["scan_barrier_kcal"], False


print("LaboratorioLeo Step 2.3: do sugars attack taurine directly? (glyceraldehyde, H2PO4- catalysed)")
print("B3LYP/def2-SVP, IEF-PCM water; quasi-RRHO free energies; barriers from the pre-assembled complex\n")
print(f"{'Reaction':48s} {'dG‡ 25C':>8s} {'dG‡ 121C':>9s} {'dG rxn 121C':>12s}  TS check")
res = {}
for step, lab in STEPS.items():
    for amine, alab in (("tau", "taurine"), ("lys", "lysine (butylamine)")):
        d = load(f"{step}_{amine}")
        name = f"{lab}, {alab}"
        if not d:
            print(f"{name:48s} not done")
            continue
        g25, g121 = d["G"]["298.15"], d["G"][str(T)]
        b, ok = barrier(d)
        res[(step, amine)] = (b, ok, g121["dG_rxn_kcal"])
        im = sorted(d["ts_imag_cm"] or [], reverse=True)
        chk = (f"verified ({im[0]:.0f}i cm-1, {100 * (d['ts_mode_on_driven_atoms'] or 0):.0f}% on reacting atoms"
               + (f"; soft modes {', '.join(f'{v:.0f}i' for v in im[1:])})" if len(im) > 1 else ")")
               if ok else f"NOT verified: using scan barrier {d['scan_barrier_kcal']:+.1f} (electronic)")
        print(f"{name:48s} {g25['dG_dagger_kcal']:8.1f} {g121['dG_dagger_kcal']:9.1f} {g121['dG_rxn_kcal']:12.1f}  {chk}")
        if d.get("reactant_drift_toward_product", 0) > 0.4:
            print(f"   note: reaction partly happened during reactant optimisation "
                  f"({100 * d['reactant_drift_toward_product']:.0f}%)")

print("\nTaurine vs lysine, step by step (intrinsic, within the complex; before the neutral-amine factor):")
for step, lab in STEPS.items():
    if (step, "tau") in res and (step, "lys") in res:
        dd = res[(step, "tau")][0] - res[(step, "lys")][0]
        print(f"  {lab:40s} barrier difference {dd:+.1f} kcal/mol -> taurine/lysine rate {math.exp(-dd / (R * T)):.2g}x")

if all((s, a) in res for s in STEPS for a in ("tau", "lys")):
    eff = {a: max(res[("E1", a)][0], res[("E2", a)][0]) for a in ("tau", "lys")}
    dd = eff["tau"] - eff["lys"]
    r_sugar = NEUTRAL_RATIO * math.exp(-dd / (R * T))
    print(f"\nRate-limiting step barrier: taurine {eff['tau']:.1f}, lysine {eff['lys']:.1f} kcal/mol (difference {dd:+.1f})")
    print(f"Per-molecule taurine/lysine ratio on the sugar route: {NEUTRAL_RATIO:.1f} (neutral amine) x "
          f"{math.exp(-dd / (R * T)):.2g} (barriers) = {r_sugar:.2g}")
    print("\nWhat it implies for the can (calibrated to measured fructoselysine, ~7% of lysine in canned pet foods):")
    for unc in (-2.0, 0.0, 2.0):
        rr = NEUTRAL_RATIO * math.exp(-(dd + unc) / (R * T))
        lo, mid, hi = (100 * (1 - math.exp(-rr * f)) for f in (FL_SHARE[1], FL_SHARE[0], FL_SHARE[2]))
        tag = "central" if unc == 0 else f"if the gap is {unc:+.0f} kcal/mol off"
        print(f"  {tag:28s} ratio {rr:6.2g} -> taurine tied up as sugar adducts: {mid:5.1f}% "
              f"(range {lo:.1f}-{hi:.1f}% across canned foods)")
    print("\nCaveats: glyceraldehyde stands in for glucose (open-chain glucose is scarce, but that affects both")
    print("amines equally); the taurine complex is charge -2 vs -1 for lysine; method uncertainty ~+/-2-3 kcal/mol")
    print("(smaller for a like-for-like comparison). Amadori products may partly revert or degrade further; a")
    print("measurement of taurine-sugar adducts before and after retorting remains the decisive test.")

for (step, amine) in res:
    d = load(f"{step}_{amine}")
    print(f"{step}_{amine}: wall time {d['wall_s'] / 3600:.1f} h")
