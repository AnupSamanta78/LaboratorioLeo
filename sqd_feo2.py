"""
LaboratorioLeo - Step 3b, stage 2: which spin state does O2 bound to iron take?
[Fe(H2O)5(O2)]2+, end-on. Hybrid quantum-classical (SQD on IBM Quantum) vs exact classical.

Why this system: in the stage-1 DFT survey (fe_spin_states.py, 11 Dec 2026) all five
functionals put the triplet (2S=2) 1-3 kcal/mol below the septet (2S=6), but the DFT "triplet"
is a broken-symmetry state (<S^2> 3.8-4.0 instead of 2.0): high-spin Fe(II) with 4 spins up
coupled to O2's 2 spins down. One Slater determinant cannot describe that coupling, so DFT's gap
is not trustworthy. An active-space wavefunction can.

What this script does, at each geometry (the DFT-optimized triplet and septet structures):
  1. Broken-symmetry UKS (B3LYP/def2-SVP, 2S=2); its natural orbitals define ONE active space
     (Fe 3d + O2 pi/pi* and their partners), used for every spin state at that geometry, so
     spin-state gaps are balanced (lesson from the 64-qubit run: separately chosen orbitals
     distort energy differences).
  2. Classical, exact in the active space: spin-pure CASCI for S = 1, 2, 3 (triplet, quintet,
     septet), plus NEVPT2 on top (adds the dynamic correlation that active-space energies lack;
     without it, spin gaps are biased toward high spin).
  3. Quantum: an LUCJ circuit per (geometry, spin sector) sampled on IBM hardware, then SQD with
     the spin fixed to the target S. Compared with CASCI, plus a random-bitstring null control.

Default size: 12 active orbitals = 24 qubits (where ibm_fez carried the clearest signal).

Usage (see README_feo2.md):
  Workspace:  --local --xyz-t T.xyz --xyz-s S.xyz              # simulated sampling, no QPU
  VM:         --dry-run --backend ibm_fez --xyz-t ... --xyz-s ...   # real-backend estimate
  VM:         --qpu --backend ibm_fez --xyz-t ... --xyz-s ...       # submit + analyse
  VM:         --job-id <ID> --xyz-t ... --xyz-s ...                 # re-analyse, no QPU time
"""
import argparse
import functools
import json
import os
import time

import numpy as np

HARTREE_KCAL = 627.509
CHARGE = 2


def read_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0].split()[0])
    return "\n".join(lines[2:2 + n]), [l.split()[0] for l in lines[2:2 + n]]


def uks(mol, dm0=None):
    from pyscf import dft
    mf = dft.UKS(mol).density_fit()
    mf.xc = "b3lyp"
    mf.level_shift = 0.2
    mf.max_cycle = 300
    mf.conv_tol = 1e-9
    mf.kernel(dm0)
    if not mf.converged:
        mf = mf.newton()
        mf.kernel(mf.make_rdm1())
    return mf


def atom_ao(mol, pred):
    sl = mol.aoslice_by_atom()
    return [i for ia in range(mol.natm) if pred(ia) for i in range(sl[ia][2], sl[ia][3])]


def spin_on(mol, dma, dmb, idx):
    s = mol.intor("int1e_ovlp")
    pop = np.einsum("ij,ji->i", dma - dmb, s)
    return float(pop[idx].sum())


def broken_symmetry(mol_bs, mol_hs, o2_idx):
    """Broken-symmetry 2S=2 solution: start from the septet density with the O2 spin flipped."""
    hs = uks(mol_hs)
    dma, dmb = hs.make_rdm1()
    o = np.ix_(o2_idx, o2_idx)
    dma2, dmb2 = dma.copy(), dmb.copy()
    dma2[o], dmb2[o] = dmb[o], dma[o]
    bs = uks(mol_bs, (dma2, dmb2))
    return bs, hs


def build_geometry(label, xyz, ncas, basis):
    """Active space from broken-symmetry natural orbitals; returns integrals and a container."""
    from pyscf import gto, scf, mcscf, ao2mo
    atoms, syms = read_xyz(xyz)
    ife = syms.index("Fe")
    io2 = [len(syms) - 2, len(syms) - 1]           # O2 is the last two atoms (fe_spin_states.py)
    assert syms[io2[0]] == syms[io2[1]] == "O", f"{xyz}: expected O2 as the last two atoms"
    mol = gto.M(atom=atoms, basis=basis, charge=CHARGE, spin=2, verbose=0)
    mol_hs = gto.M(atom=atoms, basis=basis, charge=CHARGE, spin=6, verbose=0)
    fe_idx = atom_ao(mol, lambda ia: ia == ife)
    o2_idx = atom_ao(mol, lambda ia: ia in io2)
    bs, hs = broken_symmetry(mol, mol_hs, o2_idx)
    dma, dmb = bs.make_rdm1()
    s2 = float(bs.spin_square()[0])
    info = dict(e_bs=float(bs.e_tot), e_hs=float(hs.e_tot), s2_bs=s2,
                fe_spin_bs=spin_on(mol, dma, dmb, fe_idx), o2_spin_bs=spin_on(mol, dma, dmb, o2_idx))
    print(f"   {label}: broken-symmetry UKS <S^2>={s2:.2f}, spin on Fe {info['fe_spin_bs']:+.2f}, "
          f"on O2 {info['o2_spin_bs']:+.2f}; DFT septet - BS = "
          f"{(hs.e_tot - bs.e_tot) * HARTREE_KCAL:+.1f} kcal/mol", flush=True)
    # natural orbitals of the total BS density
    s = mol.intor("int1e_ovlp")
    x = np.linalg.cholesky(s)
    occ, v = np.linalg.eigh(x.T @ (dma + dmb) @ x)
    order = np.argsort(-occ)
    occ, v = occ[order], v[:, order]
    no = np.linalg.solve(x.T, v)
    # active window: fractional occupations first, then the nearest orbitals on each side
    nel = mol.nelectron
    frac = [k for k in range(len(occ)) if 0.02 < occ[k] < 1.98]
    lo, hi = (min(frac), max(frac)) if frac else (nel // 2, nel // 2)
    act = list(range(lo, hi + 1))
    while len(act) < ncas:
        below, above = act[0] - 1, act[-1] + 1
        # add whichever neighbour is more fractional
        if below >= 0 and (2 - occ[below]) >= occ[above]:
            act.insert(0, below)
        else:
            act.append(above)
    if len(act) > ncas:
        raise SystemExit(f"{label}: {len(act)} fractionally occupied orbitals > ncas={ncas}; increase --ncas")
    ncore = act[0]
    n_act = nel - 2 * ncore
    labels = mol.ao_labels()
    d3 = [i for i, l in enumerate(labels) if "Fe" in l and "3d" in l]
    sc = s @ no
    char = []
    for k in act:
        c = no[:, k] * sc[:, k]
        char.append((float(occ[k]), float(c[d3].sum() / c.sum()), float(c[o2_idx].sum() / c.sum())))
    print(f"   {label}: active space {n_act} electrons in {ncas} orbitals ({2*ncas} qubits). "
          f"Orbital (occupation, %Fe 3d, %O2): " +
          ", ".join(f"({o:.2f},{100*f:.0f},{100*g:.0f})" for o, f, g in char), flush=True)
    # integrals (orbitals identical for every spin state at this geometry)
    rohf = scf.ROHF(mol)
    rohf.mo_coeff = no
    rohf.mo_occ = np.array([2.0] * ncore + [0.0] * (len(occ) - ncore))
    mc = mcscf.CASCI(rohf, ncas, (n_act // 2 + 1, n_act // 2 - 1))
    mc.mo_coeff = no
    h1, ecore = mc.get_h1eff()
    h2 = ao2mo.restore(1, mc.get_h2eff(), ncas)
    return dict(label=label, mol=mol, rohf=rohf, no=no, ncore=ncore, ncas=ncas, n_act=n_act,
                h1=np.asarray(h1), h2=np.asarray(h2), ecore=float(ecore), info=info, char=char,
                fe_idx=fe_idx, o2_idx=o2_idx, s=s, act=act)


def nelec_for(g, twoS):
    n = g["n_act"]
    return ((n + twoS) // 2, (n - twoS) // 2)


def casci_state(g, twoS, nevpt2=True):
    from pyscf import mcscf, mrpt
    S = twoS / 2
    ne = nelec_for(g, twoS)
    mc = mcscf.CASCI(g["rohf"], g["ncas"], ne)
    mc.fix_spin_(ss=S * (S + 1))
    mc.fcisolver.conv_tol = 1e-10
    mc.verbose = 0
    e = float(mc.kernel(g["no"])[0])
    ss = float(mc.fcisolver.spin_square(mc.ci, g["ncas"], ne)[0])
    c0sq = float(np.max(np.abs(mc.ci)) ** 2)
    dma, dmb = mc.fcisolver.make_rdm1s(mc.ci, g["ncas"], ne)
    ept2 = float(mrpt.NEVPT(mc).kernel()) if nevpt2 else float("nan")
    return dict(e_casci=e, s2=ss, c0sq=c0sq, e_nevpt2=e + ept2, dm=(dma, dmb))


def active_spin_pops(g, dma, dmb):
    """Mulliken spin on Fe and O2 from active-space spin density (core is closed-shell)."""
    c = g["no"][:, g["act"]]
    dsp = c @ (dma - dmb) @ c.T
    pop = np.einsum("ij,ji->i", dsp, g["s"])
    return float(pop[g["fe_idx"]].sum()), float(pop[g["o2_idx"]].sum())


def uccsd_amplitudes(g, twoS):
    """UCCSD in the active space, Aufbau reference for this spin sector, in the shared orbitals."""
    from pyscf import scf, cc
    na, nb = nelec_for(g, twoS)
    mol, no, ncore = g["mol"], g["no"], g["ncore"]
    uhf = scf.UHF(mol)
    uhf.mo_coeff = (no, no)
    occa = np.zeros(no.shape[1]); occa[:ncore + na] = 1
    occb = np.zeros(no.shape[1]); occb[:ncore + nb] = 1
    uhf.mo_occ = (occa, occb)
    frozen = [i for i in range(no.shape[1]) if i not in g["act"]]
    mycc = cc.UCCSD(uhf, frozen=[frozen, frozen])
    mycc.verbose = 0
    mycc.max_cycle = 200
    mycc.kernel()
    return mycc.t1, mycc.t2, bool(mycc.converged)


def lucj(g, twoS, t1, t2):
    import ffsim
    from qiskit import QuantumCircuit, QuantumRegister
    norb, nelec = g["ncas"], nelec_for(g, twoS)
    pairs_aa = [(p, p + 1) for p in range(norb - 1)]
    pairs_ab = [(p, p) for p in range(0, norb, 4)]
    op = ffsim.UCJOpSpinUnbalanced.from_t_amplitudes(
        t2, t1=t1, n_reps=1, interaction_pairs=(pairs_aa, pairs_ab, pairs_aa))
    q = QuantumRegister(2 * norb, "q")
    qc = QuantumCircuit(q)
    qc.append(ffsim.qiskit.PrepareHartreeFockJW(norb, nelec), q)
    qc.append(ffsim.qiskit.UCJOpSpinUnbalancedJW(op), q)
    return qc, op


def local_samples(g, twoS, op, shots, noise, seed):
    import ffsim
    norb, nelec = g["ncas"], nelec_for(g, twoS)
    vec = ffsim.apply_unitary(ffsim.hartree_fock_state(norb, nelec), op, norb=norb, nelec=nelec)
    rng = np.random.default_rng(seed)
    n_good = int(shots * (1 - noise))
    good = ffsim.sample_state_vector(vec, norb=norb, nelec=nelec, shots=n_good,
                                     bitstring_type=ffsim.BitstringType.BIT_ARRAY, seed=rng)
    rand = rng.integers(0, 2, size=(shots - n_good, 2 * norb)).astype(bool)
    return np.vstack([np.asarray(good, dtype=bool), rand])


def sqd(g, twoS, bits, spb, seed=3):
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian, solve_sci_batch
    S = twoS / 2
    res = diagonalize_fermionic_hamiltonian(
        g["h1"], g["h2"], bits, samples_per_batch=spb, norb=g["ncas"], nelec=nelec_for(g, twoS),
        num_batches=3, max_iterations=6, seed=seed,
        sci_solver=functools.partial(solve_sci_batch, spin_sq=S * (S + 1)))
    dma, dmb = res.sci_state.rdm(rank=1, spin_summed=False)
    dim = int(np.prod(np.asarray(res.sci_state.amplitudes).shape))
    return float(res.energy + g["ecore"]), (dma, dmb), dim


def to_bool(b):
    return b.to_bool_array() if hasattr(b, "to_bool_array") else np.asarray(b, dtype=bool)


def main():
    ap = argparse.ArgumentParser()
    m = ap.add_mutually_exclusive_group(required=True)
    m.add_argument("--local", action="store_true", help="simulated sampling (no QPU)")
    m.add_argument("--dry-run", action="store_true", help="transpile + QPU-time estimate; submits nothing")
    m.add_argument("--qpu", action="store_true", help="submit to IBM Quantum")
    m.add_argument("--job-id", default=None, help="re-analyse a finished job (no QPU time)")
    m.add_argument("--classical-only", action="store_true", help="CASCI + NEVPT2 only")
    m.add_argument("--reanalyse", action="store_true", help="use --samples (saved .npz) instead of a QPU job")
    ap.add_argument("--xyz-t", required=True, help="DFT-optimized triplet structure (fe_spin/feO2_2S2.xyz)")
    ap.add_argument("--xyz-s", required=True, help="DFT-optimized septet structure (fe_spin/feO2_2S6.xyz)")
    ap.add_argument("--ncas", type=int, default=12)
    ap.add_argument("--basis", default="def2-svp")
    ap.add_argument("--qpu-spins", type=int, nargs="+", default=[2, 6],
                    help="spin sectors (2S) sent to the QPU; CASCI/NEVPT2 always does 2, 4, 6")
    ap.add_argument("--shots", type=int, default=20000)
    ap.add_argument("--samples-per-batch", type=int, default=1000)
    ap.add_argument("--backend", default="ibm_fez")
    ap.add_argument("--fake-backend", action="store_true", help="with --dry-run: simulated ibm_fez")
    ap.add_argument("--max-seconds", type=int, default=60)
    ap.add_argument("--noise", type=float, default=0.5, help="--local: fraction of random bitstrings")
    ap.add_argument("--no-nevpt2", action="store_true")
    ap.add_argument("--samples", default=None,
                    help="re-analyse saved samples (feo2_samples.npz from an earlier run); no IBM login or QPU time")
    ap.add_argument("--spb-list", type=int, nargs="+", default=None,
                    help="fair null control: compare QPU vs random SQD at these samples-per-batch values, then stop")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", str(a.threads))
    from pyscf import lib
    lib.num_threads(a.threads)
    t0 = time.time()

    geoms = {}
    for lab, path in (("T-geom", a.xyz_t), ("S-geom", a.xyz_s)):
        print(f"[{time.time()-t0:5.0f}s] {lab} ({path}): broken-symmetry DFT and active space ...", flush=True)
        geoms[lab] = build_geometry(lab, path, a.ncas, a.basis)

    # ---- classical reference: spin-pure CASCI (+ NEVPT2) for triplet, quintet, septet
    classical = {}
    if not a.dry_run:
        for lab, g in geoms.items():
            classical[lab] = {}
            for twoS in (2, 4, 6):
                r = casci_state(g, twoS, nevpt2=not a.no_nevpt2)
                fe, o2 = active_spin_pops(g, *r["dm"])
                r.update(fe_spin=fe, o2_spin=o2)
                classical[lab][twoS] = r
                print(f"[{time.time()-t0:5.0f}s] {lab} 2S={twoS}: CASCI {r['e_casci']:.6f} (<S^2>={r['s2']:.2f}, "
                      f"lead weight {r['c0sq']:.3f}), NEVPT2 {r['e_nevpt2']:.6f}; spin Fe {fe:+.2f}, O2 {o2:+.2f}",
                      flush=True)
    if a.classical_only:
        report(geoms, classical, {}, {}, a, t0, mode="classical only")
        return

    # ---- circuits
    circuits, ops = {}, {}
    for lab, g in geoms.items():
        for twoS in a.qpu_spins:
            t1, t2, conv = uccsd_amplitudes(g, twoS)
            circuits[(lab, twoS)], ops[(lab, twoS)] = lucj(g, twoS, t1, t2)
            print(f"   circuit {lab} 2S={twoS}: {2*g['ncas']} qubits, nelec {nelec_for(g, twoS)}, UCCSD converged={conv}")
    keys = list(circuits)

    bits, mode, usage = {}, None, None
    if a.reanalyse:
        z = np.load(a.samples)
        for k in keys:
            bits[k] = np.asarray(z[f"{k[0]}_2S{k[1]}"], dtype=bool)
        mode = f"saved samples {a.samples} (no new QPU time)"
    elif a.local:
        for i, k in enumerate(keys):
            bits[k] = local_samples(geoms[k[0]], k[1], ops[k], a.shots, a.noise, seed=11 + i)
        mode = f"local simulation ({100*a.noise:.0f}% random bitstrings mixed in)"
    else:
        import ffsim
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
        from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
        if a.job_id:
            job = QiskitRuntimeService().job(a.job_id)
            result = job.result()
            for i, k in enumerate(keys):
                bits[k] = to_bool(result[i].data.meas)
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
                print(f"   {k[0]} 2S={k[1]}: {nq} physical qubits on {backend.name}, depth {t.depth()}, 2-qubit gates {n2q}")
                try:
                    dur = t.estimate_duration(backend.target, unit="s")
                except Exception:
                    dur = 2e-4
                est += a.shots * (dur + 2.5e-4)
                isa.append(t)
            print(f"   estimated QPU time: ~{est:.0f} s (~{est/60:.2f} RU) for {len(isa)} circuits x {a.shots} shots; "
                  f"cap {a.max_seconds} s")
            if a.dry_run:
                print("Dry run: nothing submitted, no QPU time used.")
                return
            sampler = SamplerV2(mode=backend)
            sampler.options.max_execution_time = a.max_seconds
            job = sampler.run(isa, shots=a.shots)
            print(f"[{time.time()-t0:5.0f}s] submitted job {job.job_id()} to {backend.name}; waiting ...", flush=True)
            result = job.result()
            for i, k in enumerate(keys):
                bits[k] = to_bool(result[i].data.meas)
            try:
                usage = job.metrics()["usage"]["quantum_seconds"]
            except Exception:
                pass
            mode = f"IBM QPU {backend.name}, job {job.job_id()}"
    if not a.reanalyse:
        np.savez("feo2_samples.npz", **{f"{k[0]}_2S{k[1]}": v for k, v in bits.items()})
        print(f"   raw samples saved to feo2_samples.npz ({mode})", flush=True)
    if a.spb_list:
        fair_null_control(geoms, classical, bits, keys, a, t0, mode)
        return

    # ---- SQD (spin fixed to the target S) and the null control
    quantum, null = {}, {}
    rng = np.random.default_rng(2026)
    for k in keys:
        g = geoms[k[0]]
        print(f"[{time.time()-t0:5.0f}s] SQD {k[0]} 2S={k[1]} ...", flush=True)
        e, dm, _ = sqd(g, k[1], bits[k], a.samples_per_batch)
        fe, o2 = active_spin_pops(g, *dm)
        quantum[k] = dict(e_sqd=e, fe_spin=fe, o2_spin=o2)
        rand = rng.integers(0, 2, size=bits[k].shape).astype(bool)
        null[k] = sqd(g, k[1], rand, a.samples_per_batch)[0]
    report(geoms, classical, quantum, null, a, t0, mode=mode, usage=usage)


def fair_null_control(geoms, classical, bits, keys, a, t0, mode):
    """QPU vs random-bitstring SQD at several shortlist sizes. At small active spaces a large
    samples-per-batch lets random bitstrings cover most of the full space, which makes the null
    control impossible to pass; small values are the fair (and large-system-realistic) regime."""
    import math
    names = {2: "triplet", 4: "quintet", 6: "septet"}
    print(f"\n==== Fair null control: SQD error vs CASCI (mHa), QPU samples vs random bitstrings ====\nMode: {mode}")
    out = {}
    for k in keys:
        g = geoms[k[0]]
        ne = nelec_for(g, k[1])
        full = math.comb(g["ncas"], ne[0]) * math.comb(g["ncas"], ne[1])
        ec = classical[k[0]][k[1]]["e_casci"]
        rand = np.random.default_rng(2026).integers(0, 2, size=bits[k].shape).astype(bool)
        print(f"\n{k[0]} {names[k[1]]} (full space {full} determinants; leading weight "
              f"{classical[k[0]][k[1]]['c0sq']:.3f})")
        print(f"   {'samples/batch':>13s} {'QPU error':>10s} {'(subspace)':>11s} {'random error':>13s} {'(subspace)':>11s}  verdict")
        rows = []
        for spb in a.spb_list:
            eq, _, dq = sqd(g, k[1], bits[k], spb)
            er, _, dr = sqd(g, k[1], rand, spb)
            dq_m, dr_m = 1000 * (eq - ec), 1000 * (er - ec)
            verdict = ("QPU better" if dq_m < dr_m - 0.5 else "random better" if dr_m < dq_m - 0.5 else "tie")
            print(f"   {spb:13d} {dq_m:10.2f} {dq:11d} {dr_m:13.2f} {dr:11d}  {verdict}", flush=True)
            rows.append(dict(spb=spb, qpu_err_mHa=dq_m, qpu_dim=dq, random_err_mHa=dr_m, random_dim=dr, verdict=verdict))
        out[f"{k[0]}_2S{k[1]}"] = dict(full_dim=full, rows=rows)
    json.dump(out, open("feo2_fair_null_control.json", "w"), indent=1)
    print(f"\nSaved feo2_fair_null_control.json (total {time.time()-t0:.0f} s)")


def report(geoms, classical, quantum, null, a, t0, mode, usage=None):
    print(f"\n==== LaboratorioLeo: spin states of O2 bound to iron, [Fe(H2O)5(O2)]2+ ====\nMode: {mode}")
    out = dict(mode=mode, qpu_seconds=usage, ncas=a.ncas, basis=a.basis, geometries={})
    names = {2: "triplet", 4: "quintet", 6: "septet"}
    for lab, g in geoms.items():
        cl = classical.get(lab, {})
        print(f"\n{lab}: {g['n_act']} electrons in {g['ncas']} orbitals; DFT broken-symmetry <S^2> "
              f"{g['info']['s2_bs']:.2f}, DFT septet - BS {(g['info']['e_hs']-g['info']['e_bs'])*HARTREE_KCAL:+.1f} kcal/mol")
        rec = dict(info=g["info"], active_character=g["char"], states={})
        if cl:
            e3 = {k: v["e_casci"] for k, v in cl.items()}
            ep = {k: v["e_nevpt2"] for k, v in cl.items()}
            print(f"   {'state':8s} {'CASCI rel':>10s} {'NEVPT2 rel':>11s} {'<S^2>':>6s} {'lead wt':>8s} {'spin Fe':>8s} {'spin O2':>8s}   (kcal/mol, vs lowest)")
            for twoS in sorted(cl):
                r = cl[twoS]
                print(f"   {names[twoS]:8s} {(e3[twoS]-min(e3.values()))*HARTREE_KCAL:10.1f} "
                      f"{(ep[twoS]-min(ep.values()))*HARTREE_KCAL:11.1f} {r['s2']:6.2f} {r['c0sq']:8.3f} "
                      f"{r['fe_spin']:+8.2f} {r['o2_spin']:+8.2f}")
                rec["states"][twoS] = {k: v for k, v in r.items() if k != "dm"}
            gs = min(ep, key=ep.get)
            print(f"   ground state (NEVPT2): {names[gs]}; triplet-septet gap "
                  f"{(ep[6]-ep[2])*HARTREE_KCAL:+.1f} kcal/mol (CASCI {(e3[6]-e3[2])*HARTREE_KCAL:+.1f})")
        for (l, twoS), q in quantum.items():
            if l != lab:
                continue
            ec = cl[twoS]["e_casci"] if cl else float("nan")
            gain = (null[(l, twoS)] - q["e_sqd"]) * 1000
            print(f"   QPU {names[twoS]:8s}: SQD {q['e_sqd']:.6f} vs CASCI {ec:.6f} -> error {(q['e_sqd']-ec)*1000:.2f} mHa; "
                  f"spin Fe {q['fe_spin']:+.2f}, O2 {q['o2_spin']:+.2f}; random-bitstring SQD higher by {gain:.2f} mHa"
                  + ("  (QPU samples carry signal)" if gain > 0.5 else "  (no clear advantage over noise)"))
            rec["states"].setdefault(twoS, {}).update(e_sqd=q["e_sqd"], e_sqd_random=null[(l, twoS)],
                                                      sqd_fe_spin=q["fe_spin"], sqd_o2_spin=q["o2_spin"])
        qs = {twoS: q["e_sqd"] for (l, twoS), q in quantum.items() if l == lab}
        if 2 in qs and 6 in qs and cl:
            print(f"   triplet-septet gap, active space: CASCI {(cl[6]['e_casci']-cl[2]['e_casci'])*HARTREE_KCAL:+.1f} | "
                  f"SQD {(qs[6]-qs[2])*HARTREE_KCAL:+.1f} kcal/mol")
        out["geometries"][lab] = rec
    print("\nNotes: CASCI/SQD gaps lack dynamic correlation (biased toward high spin); the NEVPT2 column is the "
          "classical best estimate. Positive 'septet - triplet' means the triplet is lower.")
    json.dump(out, open("feo2_results.json", "w"), indent=1, default=float)
    print(f"Saved feo2_results.json (total {time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
