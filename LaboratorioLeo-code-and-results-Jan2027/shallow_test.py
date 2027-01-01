"""
LaboratorioLeo - shallow-circuit test (free, workspace simulation, no QPU).

Problem: Fe-O2 triplet, [Fe(H2O)5(O2)]2+, 12 orbitals = 24 qubits, the multireference state
where the CCSD-seeded LUCJ circuit lost to random bitstrings on 11 Dec 2026.

Compares three sample sources for SQD, at several shortlist sizes (samples per batch):
  old     - LUCJ circuit seeded from UCCSD (as run on ibm_fez)
  shallow - 2 layers of neighbour-only orbital mixing + spin-coupling block + 2 layers,
            parameters tuned by minimising the energy (with a spin penalty) on the exact statevector
  random  - uniformly random bitstrings (null control)
Each circuit is sampled noise-free and with 50% random bitstrings mixed in (hardware-like).
Also reports two-qubit gate counts on a simulated ibm_fez.

Usage: python3 shallow_test.py --xyz feO2_start.xyz [--layers 2] [--threads 2]
Needs sqd_feo2.py in the same folder. Results: docs/quantum/quantum-shallow-circuit-test.md.
(Recovered 1 Jan 2027 from the 11 Dec 2026 session transcript; the only change is the sys.path line,
which now points at this script's folder instead of the original workspace path.)
"""
import argparse, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
HARTREE_KCAL = 627.509


def problem(xyz, ncas, cache):
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        return {k: z[k] for k in z.files}
    import sqd_feo2 as F
    g = F.build_geometry("T", xyz, ncas, "def2-svp")
    r = F.casci_state(g, 2, nevpt2=False)
    t1, t2, conv = F.uccsd_amplitudes(g, 2)
    out = dict(h1=g["h1"], h2=g["h2"], ecore=g["ecore"], ncas=ncas, nelec=np.array(F.nelec_for(g, 2)),
               e_casci=r["e_casci"], c0sq=r["c0sq"], t1a=t1[0], t1b=t1[1], t2aa=t2[0], t2ab=t2[1], t2bb=t2[2],
               ccsd_conv=conv)
    np.savez(cache, **out)
    return out


def shallow_layout(norb, layers):
    brick = [(p, p + 1) for l in range(layers) for p in range(l % 2, norb - 1, 2)]
    aa = [(p, p + 1) for p in range(norb - 1)]
    ab = [(p, p) for p in range(0, norb, 4)]
    return brick, aa, ab


def shallow_ops(x, norb, layers):
    import ffsim
    brick, aa, ab = shallow_layout(norb, layers)
    nb = len(brick)
    th1, th2 = x[:nb], x[nb:2 * nb]
    rest = x[2 * nb:]
    m = np.zeros((1, 3, norb, norb))
    i = 0
    for s, pairs in ((0, aa), (1, ab), (2, aa)):
        for (p, q) in pairs:
            m[0, s, p, q] = m[0, s, q, p] = rest[i]; i += 1
    g1 = ffsim.GivensAnsatzOp(norb, brick, thetas=th1, phis=None, phase_angles=None)
    g2 = ffsim.GivensAnsatzOp(norb, brick, thetas=th2, phis=None, phase_angles=None)
    ident = np.array([[np.eye(norb), np.eye(norb)]])
    uc = ffsim.UCJOpSpinUnbalanced(diag_coulomb_mats=m, orbital_rotations=ident)
    return [g1, uc, g2]


def n_params(norb, layers):
    brick, aa, ab = shallow_layout(norb, layers)
    return 2 * len(brick) + 2 * len(aa) + len(ab)


def apply_ops(ops, norb, nelec):
    import ffsim
    v = ffsim.hartree_fock_state(norb, nelec)
    for op in ops:
        v = ffsim.apply_unitary(v, op, norb=norb, nelec=nelec)
    return v


def old_op(P, norb):
    import ffsim
    aa = [(p, p + 1) for p in range(norb - 1)]
    ab = [(p, p) for p in range(0, norb, 4)]
    return ffsim.UCJOpSpinUnbalanced.from_t_amplitudes(
        (P["t2aa"], P["t2ab"], P["t2bb"]), t1=(P["t1a"], P["t1b"]), n_reps=1,
        interaction_pairs=(aa, ab, aa))


def sample(vec, norb, nelec, shots, noise, seed):
    import ffsim
    rng = np.random.default_rng(seed)
    n_good = int(shots * (1 - noise))
    good = ffsim.sample_state_vector(vec, norb=norb, nelec=nelec, shots=n_good,
                                     bitstring_type=ffsim.BitstringType.BIT_ARRAY, seed=rng)
    rand = rng.integers(0, 2, size=(shots - n_good, 2 * norb)).astype(bool)
    return np.vstack([np.asarray(good, dtype=bool), rand])


def sqd(P, bits, spb, seed=3):
    import functools
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian, solve_sci_batch
    norb, nelec = int(P["ncas"]), tuple(int(v) for v in P["nelec"])
    res = diagonalize_fermionic_hamiltonian(
        P["h1"], P["h2"], bits, samples_per_batch=spb, norb=norb, nelec=nelec,
        num_batches=3, max_iterations=6, seed=seed,
        sci_solver=functools.partial(solve_sci_batch, spin_sq=2.0))
    dim = int(np.prod(np.asarray(res.sci_state.amplitudes).shape))
    return float(res.energy + float(P["ecore"])), dim


def gate_count(ops, norb, nelec):
    import ffsim
    from qiskit import QuantumCircuit, QuantumRegister
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    from qiskit_ibm_runtime.fake_provider import FakeFez
    q = QuantumRegister(2 * norb); qc = QuantumCircuit(q)
    qc.append(ffsim.qiskit.PrepareHartreeFockJW(norb, nelec), q)
    for op in ops:
        if isinstance(op, ffsim.GivensAnsatzOp):
            qc.append(ffsim.qiskit.GivensAnsatzOpJW(op), q)
        else:
            qc.append(ffsim.qiskit.UCJOpSpinUnbalancedJW(op), q)
    qc.measure_all()
    pm = generate_preset_pass_manager(optimization_level=3, backend=FakeFez(), seed_transpiler=1)
    pm.pre_init = ffsim.qiskit.PRE_INIT
    t = pm.run(qc); o = t.count_ops()
    return int(sum(v for k, v in o.items() if k in ("cz", "rzz"))), int(t.depth())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xyz", required=True)
    ap.add_argument("--ncas", type=int, default=12)
    ap.add_argument("--layers", type=int, default=2)
    ap.add_argument("--maxiter", type=int, default=150)
    ap.add_argument("--shots", type=int, default=20000)
    ap.add_argument("--spb", type=int, nargs="+", default=[50, 100, 200, 400, 1000])
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", str(a.threads))
    import ffsim
    from scipy.optimize import minimize
    t0 = time.time()
    P = problem(a.xyz, a.ncas, f"feo2_T_{a.ncas}o.npz")
    norb, nelec = int(P["ncas"]), tuple(int(v) for v in P["nelec"])
    e_ex = float(P["e_casci"])
    print(f"[{time.time()-t0:5.0f}s] problem: {sum(nelec)} electrons in {norb} orbitals, nelec {nelec}; "
          f"exact triplet (CASCI) {e_ex:.6f}, leading weight {float(P['c0sq']):.3f}; UCCSD converged {bool(P['ccsd_conv'])}", flush=True)
    ham = ffsim.MolecularHamiltonian(P["h1"], P["h2"], constant=float(P["ecore"]))
    H = ffsim.linear_operator(ham, norb=norb, nelec=nelec)

    def energy(v):
        return float(np.vdot(v, H @ v).real)

    # old circuit
    oop = old_op(P, norb)
    v_old = apply_ops([oop], norb, nelec)
    print(f"   old (CCSD-seeded LUCJ): energy {energy(v_old):.6f} (error {1000*(energy(v_old)-e_ex):.1f} mHa), "
          f"<S^2> {ffsim.spin_square(v_old, norb=norb, nelec=nelec):.2f}", flush=True)

    # tune the shallow circuit
    npar = n_params(norb, a.layers)
    rng = np.random.default_rng(1)
    x0 = rng.normal(0, 0.05, npar)
    nev = [0]

    def cost(x):
        v = apply_ops(shallow_ops(x, norb, a.layers), norb, nelec)
        s2 = ffsim.spin_square(v, norb=norb, nelec=nelec)
        nev[0] += 1
        return energy(v) + 0.05 * (s2 - 2.0) ** 2
    t1 = time.time(); cost(x0); dt = time.time() - t1
    print(f"[{time.time()-t0:5.0f}s] shallow circuit: {a.layers} layers, {npar} parameters; one evaluation {dt:.2f}s; tuning ...", flush=True)
    res = minimize(cost, x0, method="L-BFGS-B", options=dict(maxiter=a.maxiter, eps=1e-5))
    sops = shallow_ops(res.x, norb, a.layers)
    v_sh = apply_ops(sops, norb, nelec)
    print(f"[{time.time()-t0:5.0f}s] tuned shallow: energy {energy(v_sh):.6f} (error {1000*(energy(v_sh)-e_ex):.1f} mHa), "
          f"<S^2> {ffsim.spin_square(v_sh, norb=norb, nelec=nelec):.2f}, {nev[0]} evaluations, converged {res.success}", flush=True)

    # gate counts on simulated ibm_fez
    g_old = gate_count([oop], norb, nelec)
    g_sh = gate_count(sops, norb, nelec)
    print(f"   two-qubit gates on simulated ibm_fez: old {g_old[0]} (depth {g_old[1]}), shallow {g_sh[0]} (depth {g_sh[1]})", flush=True)

    # SQD comparison
    sources = {}
    for name, v in (("old", v_old), ("shallow", v_sh)):
        sources[f"{name}, noise-free"] = sample(v, norb, nelec, a.shots, 0.0, 11)
        sources[f"{name}, 50% noise"] = sample(v, norb, nelec, a.shots, 0.5, 12)
    sources["random (null control)"] = np.random.default_rng(13).integers(0, 2, size=(a.shots, 2 * norb)).astype(bool)
    table = {}
    print(f"\n[{time.time()-t0:5.0f}s] SQD error vs exact (mHa), by samples per batch (subspace dimension in brackets)")
    print(f"   {'source':26s} " + " ".join(f"{s:>16d}" for s in a.spb))
    for name, bits in sources.items():
        row = []
        for spb in a.spb:
            e, dim = sqd(P, bits, spb)
            row.append((1000 * (e - e_ex), dim))
        table[name] = row
        print(f"   {name:26s} " + " ".join(f"{err:8.2f} ({dim:>6d})" for err, dim in row), flush=True)
    full = int(np.prod([__import__('math').comb(norb, n) for n in nelec]))
    print(f"   (full space: {full} determinants)")
    json.dump(dict(e_exact=e_ex, old_energy=energy(v_old), shallow_energy=energy(v_sh), layers=a.layers,
                   gates_old=g_old, gates_shallow=g_sh, spb=a.spb, table=table, full_dim=full),
              open(f"shallow_test_{a.layers}L.json", "w"), indent=1)
    print(f"\nSaved shallow_test_{a.layers}L.json (total {time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
