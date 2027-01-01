#!/usr/bin/env python3
"""
step5_optimise.py: LaboratorioLeo Step 5. Optimise processing conditions with the Step 4 v1 rate model.

Decision variables (baseline in brackets):
  T     retort temperature, 115-130 C [121]       F0   sterilisation value, min [8]; floor 6 (safety margin
                                                         above the 3-min botulinum cook; see report)
  pH    in-can pH, 6.0-6.6 [6.6]                  sugar reducing-sugar level vs baseline, 0.3-1.0 [1.0]
  w     moisture, % (wet basis), 74-82 [78]       O2   headspace: 1 normal, 0 vacuum/N2-flushed [1]
  chel  chelated copper/iron, 0/1 [0]             aox  added antioxidant, 0/1 [0]
Hold time follows from T and F0 (z = 10 C): t = F0 * 10^(-(T-121.1)/10).

Outputs (each relative to baseline, per Monte Carlo sample, then summarised):
  taurine loss (sugar route + fragment route), lysine blocked (fructoselysine + CML/CEL), CML (harmful AGE).
Objective J = median over samples of (1.0*taurine/taurine0 + 0.5*lysine/lysine0 + 0.5*CML/CML0) / 2.0.
Constraints: F0 >= 6 min (food safety, enforced by bounds); starch gelatinisation (digestibility): complete
for any retort above ~100 C at >= 60% moisture, so satisfied everywhere in the box (checked, reported).

Assumptions added in Step 5 (on top of step4_rate_model_v1.py), all labelled 'assumed':
  moisture: both amine routes are bimolecular in the water phase -> rate x [(100-w)/w] / [(22/78)]
  oxygen:   vacuum/N2 headspace x U(0.6, 0.9) on oxidative chemistry (fragment route, CML from Amadori
            oxidation); no effect on the Amadori step itself
  antioxidant: x U(0.75, 1.0) on the same oxidative chemistry
Optimisers: Bayesian optimisation (Gaussian process + expected improvement, scikit-learn) vs. a large
random search, on two boxes: 'full' (bounds above) and 'moderate' (changes a manufacturer would trial).
"""
import json
import math
import time
import warnings
warnings.filterwarnings("ignore")

import numpy as np
from scipy.stats import norm
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, ConstantKernel, WhiteKernel

S = 5000                                   # common random numbers: same samples for every evaluation
rng = np.random.default_rng(20261220)
R_GAS = 8.314462618
RT_KCAL = 1.987204e-3 * 394.15
MW = {"CML": 204.22, "Lys": 146.19, "FL": 308.33}


def lognormal(median, f, n):
    return median * np.exp(math.log(f) / 1.645 * rng.standard_normal(n))


# ---------------- shared uncertain inputs (as step4_rate_model_v1.py)
lys = rng.uniform(0.35, 0.50, S) * rng.uniform(0.06, 0.08, S) * 1e6 / MW["Lys"]
fK_FL = (lognormal(4534.0, 2.0, S) / MW["FL"]) / lys
cml0 = lognormal(37.0, 2.5, S)                              # mg/kg DM, baseline
fK_CMLCEL = cml0 / MW["CML"] * (1 + rng.uniform(0.3, 1.0, S)) / lys
free_share = rng.uniform(0.3, 1.0, S)                       # CML+CEL from free GO/MGO
fK_GO = fK_CMLCEL * free_share
R_neu = lognormal(7.5, 2.7, S)
R_A = R_neu * np.exp(-rng.normal(0.8, 1.0, S) / RT_KCAL)
Ea_A = rng.uniform(80e3, 125e3, S)
Ea_B = rng.uniform(97e3, 125e3, S)
pHx_A = rng.uniform(0.8, 1.0, S)
pHx_B = rng.uniform(0.7, 1.0, S)
sug_noise = rng.uniform(0.9, 1.1, S)
sug_B = rng.uniform(0.45, 0.6, S)
chel_A = rng.uniform(0.95, 1.0, S)
chel_B = 1 - rng.uniform(0.03, 0.35, S)
o2_low = rng.uniform(0.6, 0.9, S)
aox_f = rng.uniform(0.75, 1.0, S)

BASE = dict(T=121.0, F0=8.0, pH=6.6, sugar=1.0, w=78.0, O2=1, chel=0, aox=0)
NAMES = list(BASE)


def neutral_mult(f0, dpH):
    k = (1 - f0) / f0
    return (1 / (1 + k * 10 ** (-dpH))) / f0


def model(p):
    """Per-sample taurine loss, lysine blocked, CML for process settings p (dict)."""
    tf = (p["F0"] / BASE["F0"]) * 10 ** (-(p["T"] - BASE["T"]) / 10.0)
    Tk, T0 = p["T"] + 273.15, BASE["T"] + 273.15
    ttA = tf * np.exp(-Ea_A / R_GAS * (1 / Tk - 1 / T0))
    ttB = tf * np.exp(-Ea_B / R_GAS * (1 / Tk - 1 / T0))
    dpH = p["pH"] - BASE["pH"]
    sc = abs(dpH) / 0.3
    dil = ((100 - p["w"]) / p["w"]) / (22.0 / 78.0)
    sA = p["sugar"] * sug_noise
    sB = sug_B ** (math.log(p["sugar"]) / math.log(0.5)) if p["sugar"] < 1 else 1.0
    ox = (o2_low if p["O2"] < 0.5 else 1.0) * (aox_f if p["aox"] > 0.5 else 1.0) * \
         (chel_B if p["chel"] > 0.5 else 1.0)
    cA = chel_A if p["chel"] > 0.5 else 1.0
    # taurine
    mA_t = ttA * neutral_mult(0.21, dpH) * pHx_A ** sc * dil * sA * cA
    mB_t = ttB * neutral_mult(0.21, dpH) * pHx_B ** sc * dil * sB * ox
    tau = 1 - (1 - (1 - np.exp(-R_A * mA_t * fK_FL))) * (1 - (1 - np.exp(-R_neu * mB_t * fK_GO)))
    # lysine (its own neutral fraction)
    mA_l = ttA * neutral_mult(0.028, dpH) * pHx_A ** sc * dil * sA * cA
    mB_l = ttB * neutral_mult(0.028, dpH) * pHx_B ** sc * dil * sB * ox
    lysb = fK_FL * mA_l + fK_CMLCEL * (free_share * mB_l + (1 - free_share) * mA_l * ox)
    cml = cml0 * (free_share * mB_l + (1 - free_share) * mA_l * ox)
    return tau, lysb, cml


TAU0, LYS0, CML0 = model(BASE)
W = dict(tau=1.0, lys=0.5, cml=0.5)


def objective(p):
    tau, lysb, cml = model(p)
    j = (W["tau"] * tau / TAU0 + W["lys"] * lysb / LYS0 + W["cml"] * cml / CML0) / sum(W.values())
    return float(np.median(j))


def summary(p):
    tau, lysb, cml = model(p)
    q = lambda x: [float(np.percentile(x, k)) for k in (50, 5, 95)]
    return dict(settings=p, hold_time_min=p["F0"] * 10 ** (-(p["T"] - 121.1) / 10),
                taurine_loss=q(tau), taurine_reduction_pct=q(100 * (1 - tau / TAU0)),
                lysine_blocked=q(lysb), lysine_reduction_pct=q(100 * (1 - lysb / LYS0)),
                CML_mg_per_kgDM=q(cml), CML_reduction_pct=q(100 * (1 - cml / CML0)),
                objective=objective(p))


BOXES = {
    "full": dict(T=(115, 130), F0=(6, 12), pH=(6.0, 6.6), sugar=(0.3, 1.0), w=(74, 82),
                 O2=(0, 1), chel=(0, 1), aox=(0, 1)),
    "moderate": dict(T=(118, 126), F0=(6, 10), pH=(6.3, 6.6), sugar=(0.6, 1.0), w=(76, 80),
                     O2=(0, 1), chel=(0, 1), aox=(0, 1)),
}
BIN = {"O2", "chel", "aox"}


def decode(u, box):
    p = {}
    for i, k in enumerate(NAMES):
        lo, hi = box[k]
        v = lo + u[i] * (hi - lo)
        p[k] = int(round(v)) if k in BIN else float(v)
    return p


def bayes_opt(box, n_init=12, n_iter=48, seed=1):
    r = np.random.default_rng(seed)
    d = len(NAMES)
    U = r.random((n_init, d))
    y = np.array([objective(decode(u, box)) for u in U])
    kern = ConstantKernel(1.0) * Matern(length_scale=np.ones(d) * 0.5, nu=2.5) + WhiteKernel(1e-5)
    for _ in range(n_iter):
        gp = GaussianProcessRegressor(kernel=kern, normalize_y=True, n_restarts_optimizer=2,
                                      random_state=0).fit(U, y)
        cand = r.random((4000, d))
        cand[:200] = np.clip(U[np.argmin(y)] + 0.05 * r.standard_normal((200, d)), 0, 1)  # local refinement
        mu, sd = gp.predict(cand, return_std=True)
        best = y.min()
        z = (best - mu) / np.maximum(sd, 1e-9)
        ei = (best - mu) * norm.cdf(z) + sd * norm.pdf(z)
        u = cand[np.argmax(ei)]
        U = np.vstack([U, u])
        y = np.append(y, objective(decode(u, box)))
    i = int(np.argmin(y))
    trace = np.minimum.accumulate(y).tolist()
    return decode(U[i], box), float(y[i]), trace


def random_search(box, n=6000, seed=2):
    r = np.random.default_rng(seed)
    best, bp = 1e9, None
    for _ in range(n):
        p = decode(r.random(len(NAMES)), box)
        j = objective(p)
        if j < best:
            best, bp = j, p
    return bp, best


def one_at_a_time(box):
    rows = {}
    for k in NAMES:
        lo, hi = box[k]
        best = min((objective({**BASE, k: v}), v) for v in np.linspace(lo, hi, 9 if k not in BIN else 2))
        rows[k] = dict(best_value=float(best[1]), objective=best[0])
    return rows


if __name__ == "__main__":
    t0 = time.time()
    out = {"baseline": summary(BASE), "weights": W, "boxes": {}}
    L = ["LaboratorioLeo Step 5: optimising processing conditions (rate model v1 + Step 5 levers)",
         f"Monte Carlo samples per evaluation: {S:,} (common random numbers); objective = weighted, normalised",
         "  taurine 1.0, lysine blocked 0.5, CML 0.5 (1.00 = current practice; lower is better)", ""]
    b = out["baseline"]
    L.append(f"BASELINE: T 121 C, F0 8 min (hold {b['hold_time_min']:.1f} min), pH 6.6, sugar 100%, moisture 78%, "
             f"normal headspace, inorganic minerals, no antioxidant")
    L.append(f"  taurine loss {100*b['taurine_loss'][0]:.1f}% (90%: {100*b['taurine_loss'][1]:.1f}-"
             f"{100*b['taurine_loss'][2]:.1f}%); lysine blocked {100*b['lysine_blocked'][0]:.1f}%; "
             f"CML {b['CML_mg_per_kgDM'][0]:.0f} mg/kg DM")
    for bname, box in BOXES.items():
        tb = time.time()
        bp, bj, trace = bayes_opt(box)
        t_bo = time.time() - tb
        tr = time.time()
        rp, rj = random_search(box)
        t_rs = time.time() - tr
        s = summary(bp)
        out["boxes"][bname] = dict(bounds=box, bayes=s, bayes_trace=trace, bayes_evals=len(trace),
                                   random_search=dict(best=rp, objective=rj, evals=6000),
                                   one_at_a_time=one_at_a_time(box))
        L += ["", f"=== {bname.upper()} box: " + ", ".join(f"{k} {v[0]}-{v[1]}" for k, v in box.items()
                                                         if k not in BIN) + "; O2/chel/aox on-off ===",
              f"Bayesian optimisation ({len(trace)} evaluations, {t_bo:.0f} s): objective {bj:.3f}",
              f"Random search (6,000 evaluations, {t_rs:.0f} s): objective {rj:.3f}  "
              f"-> BO within {100*(bj-rj)/rj:+.1f}% using {100*len(trace)/6000:.0f}% of the evaluations",
              f"BO optimum: T {bp['T']:.1f} C, F0 {bp['F0']:.1f} min (hold {s['hold_time_min']:.1f} min), "
              f"pH {bp['pH']:.2f}, sugar {100*bp['sugar']:.0f}%, moisture {bp['w']:.1f}%, "
              f"headspace {'vacuum/N2' if bp['O2']==0 else 'normal'}, minerals {'chelated' if bp['chel'] else 'inorganic'}, "
              f"antioxidant {'yes' if bp['aox'] else 'no'}"]
        for lab, key, unit in (("taurine loss", "taurine_loss", "%"), ("lysine blocked", "lysine_blocked", "%")):
            v = s[key]
            red = s[key.split("_")[0] + "_reduction_pct"]
            L.append(f"  {lab}: {100*v[0]:.1f}% (90%: {100*v[1]:.1f}-{100*v[2]:.1f}%); reduction "
                     f"{red[0]:.0f}% ({red[1]:.0f}-{red[2]:.0f}%)")
        c = s["CML_mg_per_kgDM"]
        L.append(f"  CML: {c[0]:.0f} mg/kg DM; reduction {s['CML_reduction_pct'][0]:.0f}% "
                 f"({s['CML_reduction_pct'][1]:.0f}-{s['CML_reduction_pct'][2]:.0f}%)")
        L.append("  One lever at a time (best value, objective):  " + "; ".join(
            f"{k} {v['best_value']:g} -> {v['objective']:.2f}" for k, v in out["boxes"][bname]["one_at_a_time"].items()))
    L += ["", "Constraint checks: F0 >= 6 min everywhere (bounds); starch gelatinisation complete at all settings",
          "(all temperatures >> 100 C, moisture >= 74%). Not modelled: heat penetration to the can centre (high T",
          "with short holds needs thin packs, pouches or agitated retorts), palatability, texture, colour, cost.",
          f"Total run time {time.time()-t0:.0f} s"]
    rep = "\n".join(L)
    print(rep)
    json.dump(out, open("step5_results.json", "w"), indent=1, default=float)
    open("step5_report.txt", "w").write(rep + "\n")
