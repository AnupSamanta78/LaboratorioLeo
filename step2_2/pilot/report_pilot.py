"""LaboratorioLeo Step 2.2 DFT pilot report: taurine vs lysine, phosphate-catalysed water loss (MGO)."""
import json, math, os
R = 1.987204e-3
rows = {}
for n, lab in (("D_tau", "taurine"), ("D_lys", "lysine (butylamine)")):
    f = f"results/{n}.json"
    if os.path.exists(f):
        rows[n] = (lab, json.load(open(f)))
print("LaboratorioLeo Step 2.2 pilot - water loss from the methylglyoxal carbinolamine, H2PO4- catalysed")
print("B3LYP/def2-SVP, IEF-PCM water; quasi-RRHO free energies; barriers from the pre-assembled complex\n")
print(f"{'':22s} {'dG‡ 25C':>8s} {'dG‡ 121C':>9s} {'dG rxn 121C':>12s}  TS check")
for n, (lab, d) in rows.items():
    g25, g121 = d["G"]["298.15"], d["G"]["394.15"]
    chk = d["ts_status"]
    if d["ts_n_imag"] == 1:
        chk += f" ({d['ts_imag_cm'][0]:.0f}i cm-1, {100*(d['ts_mode_on_driven_atoms'] or 0):.0f}% on reacting atoms)"
    else:
        chk += f" (scan barrier {d['scan_barrier_kcal']:+.1f}, electronic)"
    print(f"{lab:22s} {g25['dG_dagger_kcal']:8.1f} {g121['dG_dagger_kcal']:9.1f} {g121['dG_rxn_kcal']:12.1f}  {chk}")
    if d.get("reactant_drift_toward_product", 0) > 0.4:
        print(f"   note: reaction partly happened during reactant optimisation ({100*d['reactant_drift_toward_product']:.0f}%)")
if len(rows) == 2:
    a = rows["D_tau"][1]["G"]["394.15"]["dG_dagger_kcal"]; b = rows["D_lys"][1]["G"]["394.15"]["dG_dagger_kcal"]
    ratio = math.exp(-(a - b) / (R * 394.15))
    print(f"\nTaurine vs lysine at 121 C: barrier difference {a-b:+.1f} kcal/mol -> taurine step is "
          f"{ratio:.2g}x the lysine rate (intrinsic, same complex form; before pH and abundance corrections)")
    print("Every 1.8 kcal/mol at 121 C is ~10x. Method uncertainty ~+/-2-3 kcal/mol, smaller for a")
    print("like-for-like comparison like this one, but the two complexes differ in charge (-2 vs -1).")
for n, (lab, d) in rows.items():
    print(f"\n{lab}: wall time {d['wall_s']/3600:.1f} h")
