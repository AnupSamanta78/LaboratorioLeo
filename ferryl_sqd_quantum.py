"""
LaboratorioLeo - ferryl transition states, quantum check, stage 2 (QPU sampling + SQD).

Reads ferryl_sqd_inputs.npz + ferryl_sqd_classical.json from stage 1 (ferryl_sqd_prep.py).
Builds one quintet LUCJ circuit per structure (tau_RC, tau_TS, lys_RC, lys_TS), samples it
(locally, or on IBM Quantum), runs SQD with the spin fixed to the quintet, and compares with
exact CASCI in the same active space. Includes the random-bitstring null control.

Question: at the H-abstraction transition state, does the quantum (SQD) wavefunction show the
same electronic picture as the classical reference - Fe(III) high spin with a substrate radical
building up - and is that picture the same for taurine (C-S site) and lysine (C-N site)?
No PySCF needed here.

Modes (exactly one):
  --local                     simulated sampling (no IBM login, no QPU time)
  --dry-run [--fake-backend]  transpile + QPU-time estimate; submits nothing
  --qpu                       submit to IBM Quantum (agree the dry-run estimate first)
  --job-id ID                 re-analyse a finished job (no QPU time)
  --samples FILE.npz          re-analyse saved samples (no IBM login)
"""
import argparse
import functools
import json
import math
import time

import numpy as np

HARTREE_KCAL = 627.509
LABELS = ["tau_RC", "tau_TS", "lys_RC", "lys_TS"]
TWO_S = 4


def load(prefix):
    z = np.load(prefix + "_inputs.npz")
    info = json.load(open(prefix + "_classical.json"))
    data = {}
    for lab in LABELS:
        if lab not in info:
            continue
        g = {k.split("__", 1)[1]: z[k] for k in z.files if k.startswith(lab + "__")}
        g["ncas"], g["n_act"] = int(g["ncas"]), int(g["n_act"])
        g["ecore"], g["e_casci_q"] = float(g["ecore"]), float(g["e_casci_q"])
        g["info"] = info[lab]
        data[lab] = g
    return data


def nelec(g):
    return ((g["n_act"] + TWO_S) // 2, (g["n_act"] - TWO_S) // 2)


def lucj(g):
    import ffsim
    from qiskit import QuantumCircuit, QuantumRegister
    norb = g["ncas"]
    pairs_aa = [(p, p + 1) for p in range(norb - 1)]
    pairs_ab = [(p, p) for p in range(0, norb, 4)]
    op = ffsim.UCJOpSpinUnbalanced.from_t_amplitudes(
        (g["t2aa"], g["t2ab"], g["t2bb"]), t1=(g["t1a"], g["t1b"]), n_reps=1,
        interaction_pairs=(pairs_aa, pairs_ab, pairs_aa))
    q = QuantumRegister(2 * norb, "q")
    qc = QuantumCircuit(q)
    qc.append(ffsim.qiskit.PrepareHartreeFockJW(norb, nelec(g)), q)
    qc.append(ffsim.qiskit.UCJOpSpinUnbalancedJW(op), q)
    return qc, op


def local_samples(g, op, shots, noise, seed):
    import ffsim
    norb = g["ncas"]
    vec = ffsim.apply_unitary(ffsim.hartree_fock_state(norb, nelec(g)), op, norb=norb, nelec=nelec(g))
    rng = np.random.default_rng(seed)
    n_good = int(shots * (1 - noise))
    good = ffsim.sample_state_vector(vec, norb=norb, nelec=nelec(g), shots=n_good,
                                     bitstring_type=ffsim.BitstringType.BIT_ARRAY, seed=rng)
    rand = rng.integers(0, 2, size=(shots - n_good, 2 * norb)).astype(bool)
    return np.vstack([np.asarray(good, dtype=bool), rand])


def sqd(g, bits, spb, seed=3):
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian, solve_sci_batch
    S = TWO_S / 2
    res = diagonalize_fermionic_hamiltonian(
        g["h1"], g["h2"], bits, samples_per_batch=spb, norb=g["ncas"], nelec=nelec(g),
        num_batches=3, max_iterations=6, seed=seed,
        sci_solver=functools.partial(solve_sci_batch, spin_sq=S * (S + 1)))
    da, db = res.sci_state.rdm(rank=1, spin_summed=False)
    spin = {k: float(np.sum((da - db) * g["M_" + k])) for k in ("Fe", "oxo_O", "substrate")}
    dim = int(np.prod(np.asarray(res.sci_state.amplitudes).shape))
    return float(res.energy + g["ecore"]), spin, dim


def to_bool(b):
    return b.to_bool_array() if hasattr(b, "to_bool_array") else np.asarray(b, dtype=bool)


def main():
    ap = argparse.ArgumentParser()
    m = ap.add_mutually_exclusive_group(required=True)
    m.add_argument("--local", action="store_true")
    m.add_argument("--dry-run", action="store_true")
    m.add_argument("--qpu", action="store_true")
    m.add_argument("--job-id", default=None)
    m.add_argument("--samples", default=None)
    ap.add_argument("--inputs", default="ferryl_sqd", help="prefix of the stage-1 files")
    ap.add_argument("--shots", type=int, default=20000)
    ap.add_argument("--spb-list", type=int, nargs="+", default=[50, 100, 300],
                    help="samples per batch for SQD; small values make the null control fair")
    ap.add_argument("--backend", default="ibm_fez")
    ap.add_argument("--fake-backend", action="store_true", help="with --dry-run: simulated ibm_fez, no login")
    ap.add_argument("--suppress", action="store_true", help="dynamical decoupling + gate/measurement twirling")
    ap.add_argument("--max-seconds", type=int, default=60, help="hard cap on QPU time (60 s = ~1 RU)")
    ap.add_argument("--noise", type=float, default=0.5, help="--local: share of random bitstrings")
    a = ap.parse_args()
    t0 = time.time()
    data = load(a.inputs)
    keys = list(data)
    circuits, ops = {}, {}
    for lab in keys:
        circuits[lab], ops[lab] = lucj(data[lab])
        g = data[lab]
        print(f"   circuit {lab}: {2*g['ncas']} qubits, {g['n_act']} electrons, quintet {nelec(g)}")

    bits, mode, usage = {}, None, None
    if a.samples:
        z = np.load(a.samples)
        bits = {k: np.asarray(z[k], dtype=bool) for k in keys}
        mode = f"saved samples {a.samples} (no new QPU time)"
    elif a.local:
        for i, k in enumerate(keys):
            bits[k] = local_samples(data[k], ops[k], a.shots, a.noise, seed=11 + i)
        mode = f"local simulation ({100*a.noise:.0f}% random bitstrings mixed in)"
    else:
        import ffsim
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
        from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
        if a.job_id:
            result = QiskitRuntimeService().job(a.job_id).result()
            bits = {k: to_bool(result[i].data.meas) for i, k in enumerate(keys)}
            mode = f"IBM QPU, job {a.job_id} (reused; no new QPU time)"
        else:
            if a.fake_backend:
                from qiskit_ibm_runtime.fake_provider import FakeFez
                backend = FakeFez()
            else:
                backend = QiskitRuntimeService().backend(a.backend)
            pm = generate_preset_pass_manager(optimization_level=3, backend=backend)
            pm.pre_init = ffsim.qiskit.PRE_INIT
            isa, est = [], 3.0
            for k in keys:
                qc = circuits[k].copy()
                qc.measure_all()
                t = pm.run(qc)
                n2q = sum(v for kk, v in t.count_ops().items() if kk in ("cz", "ecr", "cx"))
                nq = len({t.find_bit(q).index for ins in t.data for q in ins.qubits
                          if ins.operation.name not in ("barrier", "measure")})
                print(f"   {k}: {nq} physical qubits on {backend.name}, depth {t.depth()}, two-qubit gates {n2q}")
                try:
                    dur = t.estimate_duration(backend.target, unit="s")
                except Exception:
                    dur = 2e-4
                est += a.shots * (dur + 2.5e-4)
                isa.append(t)
            print(f"   estimated QPU time: ~{est:.0f} s (~{est/60:.2f} RU) for {len(isa)} circuits x {a.shots} shots; "
                  f"hard cap {a.max_seconds} s (~{a.max_seconds/60:.2f} RU)")
            if a.dry_run:
                print("Dry run: nothing submitted, no QPU time used.")
                return
            sampler = SamplerV2(mode=backend)
            sampler.options.max_execution_time = a.max_seconds
            if a.suppress:
                sampler.options.dynamical_decoupling.enable = True
                sampler.options.dynamical_decoupling.sequence_type = "XpXm"
                sampler.options.twirling.enable_gates = True
                sampler.options.twirling.enable_measure = True
            job = sampler.run(isa, shots=a.shots)
            print(f"[{time.time()-t0:5.0f}s] submitted job {job.job_id()} to {backend.name}; waiting ...", flush=True)
            result = job.result()
            bits = {k: to_bool(result[i].data.meas) for i, k in enumerate(keys)}
            try:
                usage = job.metrics()["usage"]["quantum_seconds"]
            except Exception:
                pass
            mode = f"IBM QPU {backend.name}, job {job.job_id()}"
        np.savez("ferryl_sqd_samples.npz", **bits)
        print(f"   raw samples saved to ferryl_sqd_samples.npz ({mode})", flush=True)
    if a.local:
        np.savez("ferryl_sqd_samples_local.npz", **bits)

    # ---- bit-by-bit signal check (free, immediate): occupied orbitals should read ~1, empty ~0
    print(f"\n==== LaboratorioLeo: ferryl H-abstraction, quantum check (quintet, SQD vs exact CASCI) ====\nMode: {mode}")
    out = dict(mode=mode, qpu_seconds=usage, structures={})
    for k in keys:
        g = data[k]
        na, nb = nelec(g)
        n = g["ncas"]
        f = bits[k].mean(axis=0)[::-1]            # qiskit bit order -> orbital order (alpha 0..n-1, beta 0..n-1)
        occ_a, emp_a = f[:na].mean(), f[na:n].mean()
        occ_b, emp_b = f[n:n + nb].mean(), f[n + nb:].mean()
        gap = 100 * ((occ_a + occ_b) / 2 - (emp_a + emp_b) / 2)
        print(f"   {k}: bit check - occupied orbitals read 1 in {100*(occ_a+occ_b)/2:.0f}% of shots, "
              f"empty in {100*(emp_a+emp_b)/2:.0f}% (gap {gap:.0f} points; 0 = pure noise)")
        out["structures"][k] = dict(bit_gap_points=float(gap))

    rng = np.random.default_rng(2026)
    for k in keys:
        g = data[k]
        cl = g["info"]["states"][str(TWO_S)]
        ec = g["e_casci_q"]
        full = math.comb(g["ncas"], nelec(g)[0]) * math.comb(g["ncas"], nelec(g)[1])
        rand = rng.integers(0, 2, size=bits[k].shape).astype(bool)
        print(f"\n{k}: {g['n_act']}e/{g['ncas']}o, full space {full} determinants; CASCI quintet lead weight "
              f"{cl['lead_weight']:.3f}; CASCI spin Fe {cl['spin']['Fe']:+.2f}, oxo O {cl['spin']['oxo_O']:+.2f}, "
              f"substrate {cl['spin']['substrate']:+.2f}")
        print(f"   {'samples/batch':>13s} {'QPU err mHa':>12s} {'subspace':>9s} {'random err':>11s} {'subspace':>9s} "
              f"{'SQD spin Fe/O/sub':>20s}  verdict")
        rows = []
        for spb in a.spb_list:
            eq, sq, dq = sqd(g, bits[k], spb)
            er, _, dr = sqd(g, rand, spb)
            dqm, drm = 1000 * (eq - ec), 1000 * (er - ec)
            verdict = "QPU better" if dqm < drm - 0.5 else "random better" if drm < dqm - 0.5 else "tie"
            print(f"   {spb:13d} {dqm:12.2f} {dq:9d} {drm:11.2f} {dr:9d} "
                  f"{sq['Fe']:+6.2f}/{sq['oxo_O']:+5.2f}/{sq['substrate']:+5.2f}  {verdict}", flush=True)
            rows.append(dict(spb=spb, e_sqd=eq, err_mHa=dqm, dim=dq, e_random=er, random_err_mHa=drm,
                             random_dim=dr, sqd_spin=sq, verdict=verdict))
        out["structures"][k].update(full_dim=full, e_casci=ec, casci=cl, rows=rows)

    # ---- taurine vs lysine summary
    print("\n==== Taurine (C-S) vs lysine (C-N): classical reference in the active space ====")
    print(f"   {'':8s} {'CASCI dE(TS-RC)':>16s} {'NEVPT2 dE(TS-RC)':>17s} {'TS substrate spin':>18s} {'TS Fe spin':>11s} {'TS lead wt':>11s}")
    for sub in ("tau", "lys"):
        if f"{sub}_RC" in data and f"{sub}_TS" in data:
            r, t = data[f"{sub}_RC"]["info"]["states"], data[f"{sub}_TS"]["info"]["states"]
            q = str(TWO_S)
            dc = (t[q]["e_casci"] - r[q]["e_casci"]) * HARTREE_KCAL
            dn = (t[q]["e_nevpt2"] - r[q]["e_nevpt2"]) * HARTREE_KCAL
            print(f"   {sub:8s} {dc:16.1f} {dn:17.1f} {t[q]['spin']['substrate']:+18.2f} {t[q]['spin']['Fe']:+11.2f} "
                  f"{t[q]['lead_weight']:11.3f}")
    print("   (DFT, PCM, intrinsic: taurine C-S 16.6, lysine C-N 13.5 kcal/mol. Active-space barriers use different\n"
          "    orbitals at RC and TS; NEVPT2 is the classical best estimate. SQD energies are not quoted as chemistry.)")
    json.dump(out, open("ferryl_sqd_results.json", "w"), indent=1, default=float)
    print(f"\nSaved ferryl_sqd_results.json (total {time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
