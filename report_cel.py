"""LaboratorioLeo Step 2.2 irreversible step report: phosphate-assisted 1,2-hydride shift to the CEL-type product."""
import json, math, os
R = 1.987204e-3
rows = {}
for n, lab in (("E_tau", "taurine -> N-carboxyethyl-taurine"), ("E_lys", "lysine -> CEL analogue")):
    f = f"results/{n}.json"
    if os.path.exists(f):
        rows[n] = (lab, json.load(open(f)))
print("LaboratorioLeo Step 2.2 irreversible step - methylglyoxal ketimine -> N-carboxyethyl product (1,2-hydride shift, H2PO4- assisted)")
print("B3LYP/def2-SVP, IEF-PCM water; quasi-RRHO free energies; barriers from the pre-assembled complex\n")
print(f"{'':40s} {'dG‡ 25C':>8s} {'dG‡ 121C':>9s} {'dG rxn 121C':>12s}  TS check")
for n, (lab, d) in rows.items():
    g25, g121 = d["G"]["298.15"], d["G"]["394.15"]
    chk = d["ts_status"]
    if d["ts_n_imag"] == 1:
        chk += f" ({d['ts_imag_cm'][0]:.0f}i cm-1, {100*(d['ts_mode_on_driven_atoms'] or 0):.0f}% on reacting atoms)"
    else:
        chk += f" (scan barrier {d['scan_barrier_kcal']:+.1f}, electronic)"
    print(f"{lab:40s} {g25['dG_dagger_kcal']:8.1f} {g121['dG_dagger_kcal']:9.1f} {g121['dG_rxn_kcal']:12.1f}  {chk}")
    if d.get("reactant_drift_toward_product", 0) > 0.4:
        print(f"   note: reaction partly happened during reactant optimisation ({100*d['reactant_drift_toward_product']:.0f}%)")
if len(rows) == 2:
    a = rows["E_tau"][1]["G"]["394.15"]["dG_dagger_kcal"]; b = rows["E_lys"][1]["G"]["394.15"]["dG_dagger_kcal"]
    ratio = math.exp(-(a - b) / (R * 394.15))
    print(f"\nTaurine vs lysine at 121 C: barrier difference {a-b:+.1f} kcal/mol -> taurine step is "
          f"{ratio:.2g}x the lysine rate (intrinsic, same complex form; before pH and abundance corrections)")
    print("Every 1.8 kcal/mol at 121 C is ~10x. Method uncertainty ~+/-2-3 kcal/mol, smaller for a")
    print("like-for-like comparison like this one, but the two complexes differ in charge (-2 vs -1).")
print("\nHalf-life of this step at 121 C (transition-state theory, within the complex):")
for n, (lab, d) in rows.items():
    g = d["G"]["394.15"]["dG_dagger_kcal"]
    k = 1.380649e-23 * 394.15 / 6.62607015e-34 * math.exp(-g / (R * 394.15))
    t = math.log(2) / k
    unit = f"{t:.2g} s" if t < 120 else (f"{t/60:.2g} min" if t < 7200 else f"{t/3600:.2g} h")
    print(f"  {lab:40s} {unit}   (a typical retort hold is ~30-90 min)")
for n, (lab, d) in rows.items():
    print(f"\n{lab}: wall time {d['wall_s']/3600:.1f} h")
