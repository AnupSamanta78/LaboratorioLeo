# LaboratorioLeo: Maillard pathway code

Independent research on how canning (retorting) wet dog food damages nutrients, with a focus on **taurine**.

**→ Results in plain language and in technical detail: [RESULTS.md](RESULTS.md)**

| Folder | What it does | Status |
|---|---|---|
| `step2_1/` | DFT of copper/iron + phosphate-catalysed sugar breakdown (routes A2, B2, C) | Complete |
| `sqd_quantum/` | Cu–glyoxal sample-based quantum diagonalization on IBM `ibm_fez` (20 qubits) | Complete |
| `step2_2/screening/` | xTB screening: glyoxal, methylglyoxal and malondialdehyde vs taurine and lysine | Complete |
| `step2_2/pilot/` | DFT pilot: phosphate-catalysed lock-in step, taurine vs lysine | Complete (preliminary results) |

**Environment**
- **Chemistry:** Python 3 with `pyscf`, `geometric`, `tblite`, `ase`.
- **Quantum:** `qiskit`, `qiskit-ibm-runtime`, `qiskit-addon-sqd`, `ffsim`.
- **Runtimes:** the DFT runs took hours to days on 48 vCPUs. The quantum script also runs locally with `--local`.

**Credentials:** no API keys are stored in this repository. The quantum script reads IBM credentials saved locally by `QiskitRuntimeService.save_account()`.

All results are computational predictions and need laboratory confirmation. The study covers chemistry inside the can only: it makes no claims about dog health or about specific products.
