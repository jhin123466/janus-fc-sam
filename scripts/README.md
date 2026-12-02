# L4 — the DFT gate

Every candidate that the surrogate models call a "double hit" has to survive this
pipeline before it counts. It was built for the Top-20 verification batch and reused
for every later batch.

```
SMILES ──ETKDG──▶ conformer ──GFN2-xTB──▶ optimised geometry
        ──Gaussian B3LYP/def2-SVP (gas phase)──▶ HOMO/LUMO/dipole
```

| File | Stage |
|---|---|
| `xtb_opt_verify.py` | SMILES → ETKDG conformer → GFN2-xTB optimisation → `xtb_geoms_verify/*_xtb.json` |
| `verify_run.sh` | orchestrator: xTB batch → writes `.com` inputs → 12-worker Gaussian pool → extraction |
| `extract_verify.py` | parses the Gaussian `.log` (`Alpha occ/virt eigenvalues`, `Tot=` dipole) → `verify_results.csv` |

```bash
V=$PWD/verify PY=python NWORK=12 bash verify_run.sh
```

All paths are environment-overridable (`V`, `PY`, `G16`, `NWORK`, `g16root`,
`GAUSS_EXEDIR`). Expect ~25 min for 20 molecules with 12 workers (Gaussian is the
bottleneck; xTB is minutes).

## Why this gate is not optional

| Gate | fc3 Top-20 | fc4b Top-15 |
|---|---|---|
| surrogate "double hit" | 40 % | 49 % |
| **DFT double hit** | **4/20** | **2/15** |

Two measured reasons:

1. **The dipole proxy is noisy.** MACE dipole MAE 1.1–1.2 D against G16, with
   outliers at ±2–3.8 D. Inside/outside a 2.5–3.5 D band is all it can tell you.
2. **The HOMO head is systematically shallow** (bias +0.083 eV), and much worse
   (+0.19…+0.29 eV) for single-wing conjugated extensions — the very motif that
   dominates the top of the surrogate ranking.

A positive side effect: two independent rounds (fc3 and fc4b) converged on the *same*
DFT-verified molecule (`6-Me/7-F carbazole + propyl phosphonic acid`), even though
they had different dipole bands and different chain constraints. That cross-round
agreement is the strongest single piece of evidence in the whole campaign.
