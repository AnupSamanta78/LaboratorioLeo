"""Step 2.2 screening v2 (decisive pairs): relaxed start, 0.05 A steps, forward + backward scans;
each point keeps the lower of the two passes (removes hysteresis from sudden proton jumps)."""
import json, sys, time
import numpy as np
sys.path.insert(0, ".")
import screen_xtb as s

STEPS = np.round(np.arange(3.2, 1.49, -0.05), 3)

def scan(atoms, ic, ia, nuc_idx, ds):
    out = []
    for d in ds:
        s.set_distance(atoms, ic, ia, d, nuc_idx)
        out.append((float(d), float(s.relax(atoms, fix=(ic, ia))), atoms.get_positions().copy()))
    return out

def run(e, n):
    atoms, ic, ia, ch = s.build(e, n)
    ne = len(s.conf(s.ELECTROPHILES[e][0])[0]); nn = len(s.conf(s.NUCLEOPHILES[n][0])[0])
    nuc = list(range(ne, ne + nn))
    atoms.calc = s.calc(ch)
    s.set_distance(atoms, ic, ia, STEPS[0], nuc)
    e_complex = s.relax(atoms)                      # fully relaxed pre-reaction complex
    d0 = atoms.get_distance(ic, ia)
    fwd = scan(atoms, ic, ia, nuc, STEPS)
    bwd = scan(atoms, ic, ia, nuc, STEPS[::-1])[::-1]
    prof = [(f[0], min(f[1], b[1])) for f, b in zip(fwd, bwd)]
    add = atoms.copy(); add.calc = s.calc(ch)
    add.set_positions(fwd[-1][2]); e_add = s.relax(add)
    rel = [(d, (en - e_complex) * s.EV_KCAL) for d, en in prof]
    # barrier = highest point on the path between complex and the lowest point after it
    imin = int(np.argmin([x[1] for x in rel]))
    top = max(rel[:imin + 1], key=lambda t: t[1]) if imin > 0 else (rel[0][0], 0.0)
    jumps = max(abs(rel[i+1][1] - rel[i][1]) for i in range(len(rel) - 1))
    return dict(electrophile=e, nucleophile=n, complex_dist=d0, barrier_kcal=max(top[1], 0.0),
                barrier_at=top[0], adduct_kcal=(e_add - e_complex) * s.EV_KCAL,
                adduct_bond=float(add.get_distance(ic, ia)), max_step_jump=jumps, profile=rel)

t0 = time.time(); res = []
for e in ("GO", "MGO", "MDA"):
    for n in ("taurine", "lysine (butylamine)"):
        r = run(e, n); res.append(r)
        print(f"[{time.time()-t0:4.0f}s] {e:4s}+{n:21s} complex C..N {r['complex_dist']:.2f} | barrier {r['barrier_kcal']:5.1f} at {r['barrier_at']:.2f} | "
              f"adduct {r['adduct_kcal']:6.1f} (bond {r['adduct_bond']:.2f}) | largest step change {r['max_step_jump']:.1f}", flush=True)
json.dump(res, open("screen_v2.json", "w"), indent=1)
