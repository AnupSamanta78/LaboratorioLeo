"""
LaboratorioLeo - quantum ladder rung 3 (website roadmap Step 3): 52-qubit SQD of the copper
glyoxal-route step (C_Cu)

Same chemistry and structures as rungs 1-2 (ibm_fez jobs dc9hv7i47qes73bjlqc0 at 20 qubits and
dcbbiuko36ts73d5f540 at 32 qubits). The active space grows from 15e/16o to 25e/26o (52 qubits).

At 52 qubits the exact answer (CASCI, ~10^14 determinants) can no longer be computed. The classical
reference is DMRG (block2) with a bond-dimension extrapolation: near-exact, with a stated error bar.
That is the point of this rung: the first size where the QPU-derived answer is checked against an
approximate classical method rather than an exact one.

Typical use (see README_52q.md):
  Workspace/Mac: --dry-run --fake-backend                 # transpile on a simulated ibm_fez, no IBM login
  Mac:           --dry-run --backend ibm_fez --skip-exact # real-backend estimate, submits nothing
  Mac:           --qpu --backend ibm_fez --skip-exact     # submit (only after the estimate is agreed)
  VM:            --samples sqd52_result_qpu_samples.npz --reference dmrg --threads 48

Original description of the method follows.

Question: at the copper transition state (C2-C3 bond breaking, sugar bound to Cu(II)),
does the electronic structure become strongly multireference? If yes, the DFT barrier
(16.2 kcal/mol at 121 C) is less trustworthy; if no, it is more credible.

What it does, for the verified reactant (R) and transition state (TS) from Step 2.1:
  1. B3LYP/def2-SVP (gas phase) unrestricted DFT -> natural orbitals (UNOs).
  2. Same-size active space for both structures: the 4 highest doubly occupied UNOs,
     the singly occupied one, and the 5 lowest empty ones = 9 electrons in 10 orbitals
     (20 qubits). Its Cu 3d / O / C character is printed.
  3. Exact classical answer in that active space (CASCI): energy, weight of the leading
     determinant, natural occupations  -> multireference diagnostics.
  4. LUCJ circuit (ffsim, amplitudes from UCCSD in the active space), sampled either
     locally (--local, no QPU time) or on an IBM QPU (--qpu), then SQD (qiskit-addon-sqd).
  5. Compares SQD with CASCI for R, TS and the barrier (TS - R).

QPU budget protection (--qpu): both circuits go in ONE job; shots default 20,000 each;
max_execution_time caps the job (default 90 s); actual QPU seconds are printed.

Usage
  python sqd_cu_glyoxal.py --local                 # full test, no QPU time
  python sqd_cu_glyoxal.py --qpu --backend ibm_fez # real hardware (needs saved IBM account)
  python sqd_cu_glyoxal.py --job-id <ID>           # reuse a finished job's samples (no QPU time)

Electron location: Mulliken spin populations on Cu / sugar / waters, computed from the
active-space density matrix of (a) the exact CASCI wavefunction and (b) the SQD
wavefunction built from the QPU samples.
Options: --ncas 10 --shots 20000 --max-seconds 90 --threads 4
Note: active-space energies (no dynamic correlation, gas phase) are NOT comparable to the
DFT barrier in absolute terms; the point is (a) multireference character at R vs TS and
(b) whether the QPU-based SQD reproduces the exact active-space answer.
"""
import argparse
import json
import os
import time

import numpy as np

HARTREE_KCAL = 627.509

GEOMS = {
    "R": """
O      1.291052    -0.696040    -1.084087
C      1.205647     0.288105    -0.357852
C     -0.079061     0.840885     0.208060
O      0.180392     1.740785     1.253921
C     -1.083266    -0.280084     0.582909
O     -1.518915    -1.013852    -0.500409
H      2.134430     0.832369    -0.082827
H     -0.532637     1.419411    -0.621192
H      0.478153     1.240057     2.029908
H     -0.624047    -0.902885     1.384922
H     -1.940809     0.244562     1.050961
Cu    -0.286456    -1.851241    -1.634352
O     -1.748623    -3.254279    -1.901789
H     -2.354050    -2.974320    -1.189625
H     -1.480295    -4.160383    -1.670608
O      0.834881    -2.566439    -3.143797
H      0.573979    -3.425894    -3.514855
H      1.785077    -2.641228    -2.952179
""",
    "TS": """
O      1.303592    -0.537810    -0.662158
C      1.211352     0.657972    -0.231977
C      0.132319     1.522176    -0.465555
O      0.072697     2.782934    -0.004085
C     -1.293949     0.043324     0.787548
O     -1.229518    -1.069029     0.225005
H      2.038837     1.038686     0.397847
H     -0.569385     1.330424    -1.281946
H      0.733378     2.930637     0.694552
H     -0.783740     0.220639     1.754664
H     -2.042578     0.799656     0.485080
Cu    -0.155171    -1.527938    -1.478678
O     -1.559583    -2.960743    -1.823447
H     -2.197030    -2.954461    -1.088993
H     -1.208218    -3.867079    -1.848272
O      0.549975    -1.641593    -3.394766
H      0.208915    -2.390197    -3.911855
H      1.517456    -1.712290    -3.452632
""",
}
CHARGE, SPIN = 1, 1          # [Cu(II)(H2O)2(sugar-O3-)]+ doublet, as in Step 2.1


def dmrg_reference(h1, h2, ecore, ncas, nelecas, bond_dims, threads, scratch):
    """Near-exact classical reference for active spaces too big for CASCI: spin-adapted-free
    (SZ) DMRG with block2, Fiedler orbital ordering, and a linear extrapolation of the energy
    against the discarded weight. Returns (E_extrapolated, E_largest_M, error_bar, (dma, dmb), c0sq)."""
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes
    na, nb = nelecas
    drv = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SZ, n_threads=threads,
                     stack_mem=int(4e9))
    drv.initialize_system(n_sites=ncas, n_elec=na + nb, spin=na - nb)
    idx = drv.orbital_reordering(h1, h2)
    h1r, h2r = h1[idx][:, idx], h2[idx][:, idx][:, :, idx][:, :, :, idx]
    mpo = drv.get_qc_mpo(h1e=h1r, g2e=h2r, ecore=ecore, iprint=0)
    energies, dws = [], []
    ket = drv.get_random_mps(tag="KET", bond_dim=bond_dims[0], nroots=1)
    for i, m in enumerate(bond_dims):
        nsweep = 12 if i == 0 else 6
        e = drv.dmrg(mpo, ket, n_sweeps=nsweep, bond_dims=[m] * nsweep,
                     noises=[1e-5] * (nsweep // 2) + [0] * (nsweep - nsweep // 2),
                     thrds=[1e-8] * nsweep, iprint=0)
        dw = float(drv.get_dmrg_results()[1][-1])
        energies.append(float(e)); dws.append(dw)
        print(f"      DMRG M={m:5d}: E={e:.6f}  discarded weight={dw:.2e}", flush=True)
    e_best = energies[-1]
    if len(energies) >= 3 and all(w == w for w in dws[-3:]):
        a, b = np.polyfit(dws[-3:], energies[-3:], 1)
        e_ext = float(b)
        err = abs(e_ext - e_best) / 5.0      # common rule of thumb: 1/5 of the extrapolation distance
    else:
        e_ext, err = e_best, float("nan")
    dm = np.asarray(drv.get_1pdm(ket))      # SZ: shape (2, n, n), in the reordered basis
    inv = np.argsort(idx)
    dma, dmb = dm[0][inv][:, inv], dm[1][inv][:, inv]
    try:
        dets, coeffs = drv.get_csf_coefficients(ket, cutoff=0.05, iprint=0)
        c0sq = float(np.max(np.abs(coeffs)) ** 2)
    except Exception:
        c0sq = float("nan")
    return e_ext, e_best, err, (dma, dmb), c0sq


def active_space(label, ncas, basis, quick, reference="casci", bond_dims=(250, 500, 1000, 1500),
                 threads=4):
    """UKS natural orbitals -> active-space integrals, CASCI reference, UCCSD amplitudes."""
    from pyscf import gto, dft, scf, mcscf, cc

    mol = gto.M(atom=GEOMS[label], basis=basis, charge=CHARGE, spin=SPIN, verbose=0)
    mf = dft.UKS(mol).density_fit()
    mf.xc = "b3lyp"
    mf.level_shift = 0.2
    mf.max_cycle = 300
    mf.conv_tol = 1e-8
    mf.kernel()
    if not mf.converged:
        mf = mf.newton()
        mf.kernel(mf.make_rdm1())
    # natural orbitals of the total density
    dm = mf.make_rdm1()
    s = mol.intor("int1e_ovlp")
    dmt = dm[0] + dm[1]
    x = np.linalg.cholesky(s)               # S = L L^T
    occ, v = np.linalg.eigh(x.T @ dmt @ x)
    order = np.argsort(-occ)
    occ, v = occ[order], v[:, order]
    no = np.linalg.solve(x.T, v)            # natural orbitals in AO basis
    nelec = mol.nelectron
    nb, na = (nelec - SPIN) // 2, (nelec + SPIN) // 2      # beta, alpha
    nd_act = (ncas - 1) // 2 if ncas % 2 else ncas // 2 - 1
    nd_act = min(nd_act, nb)
    ncore = nb - nd_act
    nelecas = (na - ncore, nb - ncore)
    act = list(range(ncore, ncore + ncas))

    # character of active orbitals (Mulliken, % on Cu 3d)
    labels = mol.ao_labels()
    cu_d = [i for i, l in enumerate(labels) if "Cu" in l and "3d" in l]
    sc = s @ no
    comp = [(no[:, k] * sc[:, k]) for k in act]
    cu_d_frac = [float(c[cu_d].sum() / c.sum()) for c in comp]

    # ROHF-type container carrying the natural orbitals, for CASCI and ffsim
    rohf = scf.ROHF(mol)
    rohf.mo_coeff = no
    mocc = np.zeros(no.shape[1])
    mocc[:nb] = 2
    mocc[nb:na] = 1
    rohf.mo_occ = mocc
    rohf.e_tot = mf.e_tot
    mc = mcscf.CASCI(rohf, ncas, nelecas)
    mc.fcisolver.spin = SPIN
    mc.fcisolver.conv_tol = 1e-10
    mc.verbose = 0
    mc.mo_coeff = no
    h1, ecore = mc.get_h1eff()
    from pyscf import ao2mo
    h2 = ao2mo.restore(1, mc.get_h2eff(), ncas)
    aoslc = mol.aoslice_by_atom()
    grp = {"Cu": [], "sugar": [], "waters": []}
    for ia in range(mol.natm):
        idx = list(range(aoslc[ia][2], aoslc[ia][3]))
        key = "Cu" if mol.atom_symbol(ia) == "Cu" else ("sugar" if ia <= 10 else "waters")
        grp[key] += idx
    e_ref_err, e_ref_best = float("nan"), float("nan")
    np.savez(f"sqd{2*ncas}_integrals_{label}.npz", h1=np.asarray(h1), h2=np.asarray(h2),
             ecore=float(ecore), nelecas=np.array(nelecas), c_act=no[:, act])
    if reference == "none":
        e_cas, c0sq, dm1s_cas, noons = float("nan"), float("nan"), None, []
    elif reference == "casci":
        e_cas = mc.kernel(no)[0]
        ci = mc.ci
        c0sq = float(np.max(np.abs(ci)) ** 2)
        dm1s_cas = mc.fcisolver.make_rdm1s(ci, ncas, nelecas)
        dm1 = mc.fcisolver.make_rdm1(ci, ncas, nelecas)
        noons = np.sort(np.linalg.eigvalsh(dm1))[::-1]
        e_ref_best = e_cas
    else:   # dmrg
        print(f"   {label}: DMRG reference, bond dimensions {list(bond_dims)} ...", flush=True)
        e_cas, e_ref_best, e_ref_err, dm1s_cas, c0sq = dmrg_reference(
            np.asarray(h1), np.asarray(h2), float(ecore), ncas, nelecas, list(bond_dims),
            threads, f"/tmp/dmrg_{label}")
        noons = np.sort(np.linalg.eigvalsh(dm1s_cas[0] + dm1s_cas[1]))[::-1]

    # UCCSD amplitudes in the active space (core frozen, virtuals beyond active frozen)
    uhf = scf.UHF(mol)
    uhf.mo_coeff = (no, no)
    occa = np.zeros(no.shape[1]); occa[:na] = 1
    occb = np.zeros(no.shape[1]); occb[:nb] = 1
    uhf.mo_occ = (occa, occb)
    uhf.e_tot = mf.e_tot
    frozen = [i for i in range(no.shape[1]) if i not in act]
    mycc = cc.UCCSD(uhf, frozen=[frozen, frozen])
    mycc.verbose = 0
    mycc.max_cycle = 200
    mycc.kernel()
    t1, t2 = mycc.t1, mycc.t2
    return dict(label=label, e_uks=float(mf.e_tot), e_cas=float(e_cas), ecore=float(ecore),
                e_ref_best=float(e_ref_best), e_ref_err=float(e_ref_err), reference=reference,
                c_act=no[:, act], s=s, groups=grp, dm1s_cas=dm1s_cas,
                h1=np.asarray(h1), h2=np.asarray(h2), ncas=ncas, nelecas=nelecas,
                c0sq=c0sq, noons=[float(v) for v in noons], cu_d_frac=cu_d_frac,
                uno_occ_active=[float(v) for v in occ[act]], ccsd_conv=bool(mycc.converged),
                t1=t1, t2=t2)


def spin_pops(d, dma, dmb):
    """Mulliken spin population (alpha - beta electrons) on Cu, sugar and waters from an
    active-space density matrix. Core orbitals are doubly occupied, so they carry no spin:
    the active space alone gives the molecule's full spin distribution in this model."""
    c = d["c_act"]
    p = c @ (np.asarray(dma) - np.asarray(dmb)) @ c.T
    pop = np.einsum("ij,ji->i", p, d["s"])
    return {k: float(pop[v].sum()) for k, v in d["groups"].items()}


def configure_suppression(sampler):
    """Error suppression for sampling. Dynamical decoupling fills idle periods with X+/X- pulse
    pairs; Pauli twirling randomizes the 2-qubit gates (coherent -> stochastic noise) and the
    measurements (bit flips undone classically by the Sampler). No mitigation (ZNE/PEC): those
    act on expectation values, not on the raw samples SQD needs."""
    o = sampler.options
    o.dynamical_decoupling.enable = True
    o.dynamical_decoupling.sequence_type = "XpXm"
    o.twirling.enable_gates = True
    o.twirling.enable_measure = True
    o.twirling.num_randomizations = "auto"
    o.twirling.shots_per_randomization = "auto"
    return sampler


def lucj_circuit(d, n_reps=1):
    import ffsim
    from qiskit import QuantumCircuit, QuantumRegister
    norb, nelec = d["ncas"], d["nelecas"]
    # heavy-hex friendly interactions: same-spin neighbours, opposite-spin every 4th orbital
    pairs_aa = [(p, p + 1) for p in range(norb - 1)]
    pairs_ab = [(p, p) for p in range(0, norb, 4)]
    op = ffsim.UCJOpSpinUnbalanced.from_t_amplitudes(
        d["t2"], t1=d["t1"], n_reps=n_reps, interaction_pairs=(pairs_aa, pairs_ab, pairs_aa))
    q = QuantumRegister(2 * norb, "q")
    qc = QuantumCircuit(q)
    qc.append(ffsim.qiskit.PrepareHartreeFockJW(norb, nelec), q)
    qc.append(ffsim.qiskit.UCJOpSpinUnbalancedJW(op), q)
    return qc, op


def local_samples(d, op, shots, noise, seed):
    """Exact LUCJ state sampled locally; `noise` = fraction of uniformly random bitstrings
    mixed in to imitate hardware error."""
    import ffsim
    norb, nelec = d["ncas"], d["nelecas"]
    vec = ffsim.hartree_fock_state(norb, nelec)
    vec = ffsim.apply_unitary(vec, op, norb=norb, nelec=nelec)
    rng = np.random.default_rng(seed)
    n_good = int(shots * (1 - noise))
    strings = ffsim.sample_state_vector(vec, norb=norb, nelec=nelec, shots=n_good,
                                        bitstring_type=ffsim.BitstringType.BIT_ARRAY, seed=rng)
    rand = rng.integers(0, 2, size=(shots - n_good, 2 * norb)).astype(bool)
    return np.vstack([np.asarray(strings, dtype=bool), rand])


def run_sqd(d, bits, seed, spb=1000):
    from qiskit_addon_sqd.fermion import diagonalize_fermionic_hamiltonian
    res = diagonalize_fermionic_hamiltonian(
        d["h1"], d["h2"], bits, samples_per_batch=spb, norb=d["ncas"], nelec=d["nelecas"],
        num_batches=3, max_iterations=6, seed=seed)
    dma, dmb = res.sci_state.rdm(rank=1, spin_summed=False)
    return float(res.energy + d["ecore"]), (dma, dmb)


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--local", action="store_true", help="simulate sampling locally (no QPU)")
    g.add_argument("--qpu", action="store_true", help="run on IBM Quantum hardware")
    g.add_argument("--job-id", default=None, help="reuse samples from a finished QPU job (no QPU time)")
    g.add_argument("--samples", default=None, help="reuse QPU samples saved in a *_samples.npz file (no IBM login needed)")
    ap.add_argument("--label", default="", help="text recorded with --samples, e.g. the job ID")
    g.add_argument("--build-only", action="store_true", help="build active spaces + circuits, print sizes, stop")
    g.add_argument("--dry-run", action="store_true", help="transpile for --backend and estimate QPU time; submits nothing")
    ap.add_argument("--skip-exact", action="store_true", help="skip the classical reference (same as --reference none)")
    ap.add_argument("--reference", choices=("dmrg", "casci", "none"), default="dmrg",
                    help="classical reference: dmrg (default, 52 qubits), casci (only up to ~32 qubits), none")
    ap.add_argument("--bond-dims", default="250,500,1000,1500", help="DMRG bond-dimension schedule")
    ap.add_argument("--fake-backend", action="store_true",
                    help="with --dry-run: transpile on a simulated ibm_fez (FakeFez); no IBM login needed")
    ap.add_argument("--samples-per-batch", type=int, default=1000)
    ap.add_argument("--backend", default=None, help="e.g. ibm_fez (default: least busy)")
    ap.add_argument("--ncas", type=int, default=26)
    ap.add_argument("--shots", type=int, default=20000)
    ap.add_argument("--suppress", action="store_true",
                    help="--qpu: error suppression (dynamical decoupling XpXm + gate and measurement twirling)")
    ap.add_argument("--null-control", action="store_true",
                    help="also run SQD on uniformly random bitstrings (same count) to test whether the QPU samples carry signal")
    ap.add_argument("--max-seconds", type=int, default=150)
    ap.add_argument("--noise", type=float, default=0.5, help="--local only: random-bitstring fraction")
    ap.add_argument("--basis", default="def2-svp")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    if a.skip_exact:
        a.reference = "none"
    bond_dims = tuple(int(x) for x in a.bond_dims.split(","))
    os.environ.setdefault("OMP_NUM_THREADS", str(a.threads))
    from pyscf import lib
    lib.num_threads(a.threads)
    t0 = time.time()

    data = {}
    for lab in ("R", "TS"):
        print(f"[{time.time()-t0:5.0f}s] {lab}: DFT natural orbitals, reference ({a.reference}), UCCSD ...", flush=True)
        data[lab] = active_space(lab, a.ncas, a.basis, False, a.reference, bond_dims, a.threads)
        d = data[lab]
        print(f"   active space {sum(d['nelecas'])}e/{d['ncas']}o ({2*d['ncas']} qubits); "
              f"Cu 3d share per orbital: {', '.join(f'{100*f:.0f}%' for f in d['cu_d_frac'])}")
        print(f"   reference ({a.reference}) E={d['e_cas']:.6f} (+/-{1000*d['e_ref_err']:.2f} mHa)  leading determinant weight={d['c0sq']:.3f}  "
              f"natural occupations: {', '.join(f'{v:.3f}' for v in d['noons'])}", flush=True)

    circuits, ops = {}, {}
    for lab in ("R", "TS"):
        circuits[lab], ops[lab] = lucj_circuit(data[lab])

    if a.build_only:
        for lab in ("R", "TS"):
            qc = circuits[lab].decompose(reps=3)
            print(f"   {lab}: {qc.num_qubits} qubits, untranspiled 2-qubit gates "
                  f"{sum(1 for ins in qc.data if ins.operation.num_qubits == 2)}")
        print(f"Build only: done in {time.time()-t0:.0f} s")
        return

    bits = {}
    usage = None
    if a.job_id:
        from qiskit_ibm_runtime import QiskitRuntimeService
        job = QiskitRuntimeService().job(a.job_id)
        print(f"[{time.time()-t0:5.0f}s] fetching samples from finished job {a.job_id} "
              f"({job.backend().name}); no new QPU time", flush=True)
        result = job.result()
        for i, lab in enumerate(("R", "TS")):
            bits[lab] = result[i].data.meas
        try:
            usage = job.metrics()["usage"]["quantum_seconds"]
        except Exception:
            usage = None
        mode = f"IBM QPU {job.backend().name}, job {a.job_id} (samples reused)"
    elif a.samples:
        z = np.load(a.samples)
        for lab in ("R", "TS"):
            raw = z[lab]
            bits[lab] = (raw if raw.dtype == bool else
                         np.array([[ch == "1" for ch in str(b)] for b in raw], dtype=bool))
            print(f"   {lab}: {len(bits[lab])} saved bitstrings x {bits[lab].shape[1]} bits")
        mode = f"IBM QPU samples from file {a.samples} {a.label}".strip()
    elif a.local:
        for i, lab in enumerate(("R", "TS")):
            bits[lab] = local_samples(data[lab], ops[lab], a.shots, a.noise, seed=11 + i)
        mode = f"local simulation ({100*a.noise:.0f}% random bitstrings mixed in)"
    else:   # --qpu or --dry-run
        import ffsim
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
        from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
        if a.fake_backend:
            if not a.dry_run:
                raise SystemExit("--fake-backend is for --dry-run only")
            from qiskit_ibm_runtime.fake_provider import FakeFez
            backend = FakeFez()
        else:
            service = QiskitRuntimeService()
            backend = service.backend(a.backend) if a.backend else service.least_busy(operational=True, simulator=False)
        pm = generate_preset_pass_manager(optimization_level=3, backend=backend)
        pm.pre_init = ffsim.qiskit.PRE_INIT
        isa = []
        for lab in ("R", "TS"):
            qc = circuits[lab].copy()
            qc.measure_all()
            t = pm.run(qc)
            n_active = len({t.find_bit(q).index for ins in t.data for q in ins.qubits
                            if ins.operation.name not in ("barrier", "measure")})
            print(f"   {lab}: {n_active} physical qubits used on {backend.name}, depth {t.depth()}, "
                  f"2-qubit gates {sum(v for k, v in t.count_ops().items() if k in ('cz', 'ecr', 'cx'))}")
            isa.append(t)
        est = 0.0
        for t in isa:
            try:
                dur = t.estimate_duration(backend.target, unit="s")
            except Exception:
                dur = 2e-4
            est += a.shots * (dur + 2.5e-4)       # circuit + default repetition delay per shot
        est += 3.0                                 # job overhead
        print(f"   estimated QPU time: ~{est:.0f} s (~{est/60:.2f} RU) for {len(isa)} circuits x {a.shots} shots; "
              f"cap set to {a.max_seconds} s")
        if a.suppress:
            est += 2.0 * len(isa)                 # twirled variants: small extra compile/load overhead
            print(f"   with suppression (twirling overhead): ~{est:.0f} s (~{est/60:.2f} RU)")
        if a.dry_run:
            if a.suppress:      # check the options are accepted, without submitting
                from qiskit_ibm_runtime.fake_provider import FakeFez
                configure_suppression(SamplerV2(mode=FakeFez()))
                print("   suppression options validated")
            print("Dry run: nothing submitted, no QPU time used.")
            return
        sampler = SamplerV2(mode=backend)
        sampler.options.max_execution_time = a.max_seconds
        if a.suppress:
            configure_suppression(sampler)
            print("   error suppression ON: dynamical decoupling (XpXm), gate + measurement twirling")
        job = sampler.run(isa, shots=a.shots)
        print(f"[{time.time()-t0:5.0f}s] submitted job {job.job_id()} to {backend.name}; waiting ...", flush=True)
        result = job.result()
        for i, lab in enumerate(("R", "TS")):
            bits[lab] = result[i].data.meas
        try:
            usage = job.metrics()["usage"]["quantum_seconds"]
        except Exception:
            usage = None
        mode = f"IBM QPU {backend.name}, job {job.job_id()}"

    print(f"[{time.time()-t0:5.0f}s] SQD post-processing ...", flush=True)
    e_sqd, dm_sqd = {}, {}
    for lab in ("R", "TS"):
        e_sqd[lab], dm_sqd[lab] = run_sqd(data[lab], bits[lab], seed=3, spb=a.samples_per_batch)

    e_null = {}
    if a.null_control:
        # Pure-noise control: if random bitstrings give the same SQD energy as the QPU samples,
        # the hardware added no information beyond what configuration recovery supplies.
        print(f"[{time.time()-t0:5.0f}s] null control: SQD on uniformly random bitstrings ...", flush=True)
        rng = np.random.default_rng(2026)
        for lab in ("R", "TS"):
            n = len(bits[lab].get_bitstrings()) if hasattr(bits[lab], "get_bitstrings") else len(bits[lab])
            rand = rng.integers(0, 2, size=(n, 2 * a.ncas)).astype(bool)
            e_null[lab] = run_sqd(data[lab], rand, seed=3, spb=a.samples_per_batch)[0]
    out = dict(mode=mode, qpu_seconds=usage, shots=a.shots, basis=a.basis, results={})
    print(f"\n==== LaboratorioLeo: {2*a.ncas}-qubit SQD of the copper glyoxal-route step ====")
    print(f"Mode: {mode}" + (f"; QPU time used: {usage:.1f} s" if usage else ""))
    print(f"{'':4s} {'reference ('+a.reference+')':>16s} {'SQD':>16s} {'SQD - ref (mHa)':>16s} {'ref +/- (mHa)':>14s} {'lead det weight':>16s}")
    for lab in ("R", "TS"):
        d = data[lab]
        err = (e_sqd[lab] - d["e_cas"]) * 1000 if d["e_cas"] == d["e_cas"] else float("nan")
        print(f"{lab:4s} {d['e_cas']:16.6f} {e_sqd[lab]:16.6f} {err:16.2f} {1000*d['e_ref_err']:14.2f} {d['c0sq']:16.3f}")
        out["results"][lab] = dict(e_ref=d["e_cas"], e_ref_largest_M=d["e_ref_best"],
                                   e_ref_err_mHa=1000 * d["e_ref_err"], reference=a.reference, e_sqd=e_sqd[lab], err_mHa=err, c0sq=d["c0sq"],
                                   noons=d["noons"], cu_d_frac=d["cu_d_frac"], e_uks=d["e_uks"])
    b_cas = (data["TS"]["e_cas"] - data["R"]["e_cas"]) * HARTREE_KCAL
    b_sqd = (e_sqd["TS"] - e_sqd["R"]) * HARTREE_KCAL
    b_dft = (data["TS"]["e_uks"] - data["R"]["e_uks"]) * HARTREE_KCAL
    if e_null:
        print("\nNull control (random bitstrings instead of QPU samples):")
        for lab in ("R", "TS"):
            gain = (e_null[lab] - e_sqd[lab]) * 1000
            print(f"   {lab}: SQD from random {e_null[lab]:.6f} | from QPU {e_sqd[lab]:.6f} | "
                  f"QPU lower by {gain:.2f} mHa" + ("  (QPU samples carry signal)" if gain > 0.5 else
                                                     "  (no clear QPU advantage over noise)"))
        b_null = (e_null["TS"] - e_null["R"]) * HARTREE_KCAL
        print(f"   barrier from random samples: {b_null:.1f} kcal/mol")
        out["null_control"] = dict(e_sqd_random=e_null, barrier_random_kcal=b_null)
    print(f"\nTS - R energy (kcal/mol): DFT gas-phase {b_dft:.1f} | {a.reference} {b_cas:.1f} | SQD {b_sqd:.1f}")
    print("(Active-space energies lack dynamic correlation; compare them with each other, not with DFT.)")
    # where the unpaired electron lives: Cu 3d share of the singly occupied natural orbital
    somo_cu = {}
    for lab in ("R", "TS"):
        d = data[lab]
        k = int(np.argmin([abs(v - 1.0) for v in d["uno_occ_active"]]))
        somo_cu[lab] = d["cu_d_frac"][k]
    print(f"\nUnpaired-electron orbital on copper 3d: R {100*somo_cu['R']:.0f}% -> TS {100*somo_cu['TS']:.0f}%"
          + ("  (classical orbitals; see spin populations below)" if somo_cu["TS"] < somo_cu["R"] - 0.1 else ""))
    out["somo_cu_3d_share"] = somo_cu
    # electron location from the wavefunctions themselves: exact vs QPU-derived (SQD)
    print("\nWhere is the unpaired electron? Spin population (1.00 = one whole unpaired electron)")
    print(f"{'':4s} {'source':22s} {'on Cu':>8s} {'on sugar':>9s} {'on waters':>10s}")
    spins = {}
    for lab in ("R", "TS"):
        d = data[lab]
        sp_cas = spin_pops(d, *d["dm1s_cas"]) if d["dm1s_cas"] is not None else {k: float("nan") for k in ("Cu", "sugar", "waters")}
        sp_sqd = spin_pops(d, *dm_sqd[lab])
        spins[lab] = dict(exact=sp_cas, sqd=sp_sqd)
        for src, sp in ((f"reference ({a.reference})", sp_cas), ("QPU-derived (SQD)", sp_sqd)):
            print(f"{lab:4s} {src:22s} {sp['Cu']:8.2f} {sp['sugar']:9.2f} {sp['waters']:10.2f}")
    dcu = spins["TS"]["sqd"]["Cu"] - spins["R"]["sqd"]["Cu"]
    print(f"Change on Cu from R to TS (QPU-derived): {dcu:+.2f}"
          + ("  -> unpaired spin moves onto the sugar, i.e. an electron moves from sugar to copper"
             if dcu < -0.05 else ""))
    out["spin_populations"] = spins
    mr = {lab: (1.0 - data[lab]["c0sq"]) for lab in ("R", "TS")}  # nan if --skip-exact
    print(f"\nMultireference character (1 - leading weight): R {mr['R']:.3f} | TS {mr['TS']:.3f}")
    verdict = ("classical reference skipped: rerun with --samples on the VM for the verdict"
               if mr["TS"] != mr["TS"] else
               "TS is strongly multireference: treat the DFT barrier with caution"
               if mr["TS"] > 0.2 and mr["TS"] > mr["R"] + 0.1 else
               "TS is not much more multireference than R: supports the DFT barrier")
    print("Verdict: " + verdict)
    out.update(barrier_kcal=dict(dft_gas=b_dft, casci=b_cas, sqd=b_sqd), multireference=mr, verdict=verdict)
    tag = f"sqd{2*a.ncas}"
    fn = (f"{tag}_result_local.json" if a.local else
          f"{tag}_result_qpu_reused.json" if (a.job_id or a.samples) else f"{tag}_result_qpu.json")
    np.savez(fn.replace(".json", "_samples.npz"),
             **{lab: np.asarray(bits[lab].get_bitstrings() if hasattr(bits[lab], "get_bitstrings") else bits[lab])
                for lab in ("R", "TS")})
    json.dump(out, open(fn, "w"), indent=1)
    print(f"\nSaved {fn}  (total wall time {time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
