"""LaboratorioLeo Step 2.2 - like-for-like permanent step (hydride shift): taurine vs lysine."""
import json, math, os
R = 1.987204e-3
f = json.load(open("results/F_tau.json")) if os.path.exists("results/F_tau.json") else None
l = json.load(open("results/E_lys.json"))
print("LaboratorioLeo Step 2.2 - permanent step (1,2-hydride shift to the N-carboxyethyl product)")
print("B3LYP/def2-SVP, IEF-PCM water; quasi-RRHO; both barriers measured from their pre-assembled complex\n")
print(f"{'':36s} {'dG‡ 25C':>8s} {'dG‡ 121C':>9s}  TS check / geometry at TS")
if f:
    g = f["ts_geometry"]
    print(f"{'taurine -> N-carboxyethyl-taurine':36s} {f['G']['298.15']['dG_dagger_kcal']:8.1f} "
          f"{f['G']['394.15']['dG_dagger_kcal']:9.1f}  {f['ts_status']} "
          f"({(f['ts_imag_cm'] or [0])[0]:.0f}i cm-1, {100*(f['ts_mode_on_hydride_atoms'] or 0):.0f}% on H/C/C; "
          f"H-C2 {g['H_C2']:.2f}, H-C1 {g['H_C1']:.2f} A)")
    print(f"   hydride scan, dE vs reactant (kcal/mol): {f['scan_dE_kcal']}")
print(f"{'lysine -> CEL analogue (E_lys)':36s} {l['G']['298.15']['dG_dagger_kcal']:8.1f} "
      f"{l['G']['394.15']['dG_dagger_kcal']:9.1f}  {l['ts_status']} ({l['ts_imag_cm'][0]:.0f}i cm-1)")
if f:
    a, b = f["G"]["394.15"]["dG_dagger_kcal"], l["G"]["394.15"]["dG_dagger_kcal"]
    print(f"\nTaurine vs lysine at 121 C: {a-b:+.1f} kcal/mol -> taurine step is {math.exp(-(a-b)/(R*394.15)):.2g}x the lysine rate")
    for lab, dg in (("taurine", a), ("lysine", b)):
        k = 1.380649e-23 * 394.15 / 6.62607015e-34 * math.exp(-dg / (R * 394.15))
        t = math.log(2) / k
        print(f"  half-life at 121 C, {lab:8s}: " + (f"{t:.2g} s" if t < 120 else f"{t/60:.2g} min" if t < 7200 else f"{t/3600:.2g} h")
              + "   (retort hold ~30-90 min)")
    print(f"\nwall time {f['wall_s']/3600:.1f} h")
