#!/usr/bin/env python3
"""DFT 验证批 Top20: SMILES -> ETKDG -> GFN2-xTB 优化 -> vXXX_xtb.json (fc 轮候选验证)"""
import json, sys
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.optimize import BFGS
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from tblite.ase import TBLite
RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).parent
OUT = HERE / "xtb_geoms_verify"
OUT.mkdir(parents=True, exist_ok=True)
POP = HERE / "dft_verify_top20_smiles.txt"

smis = [l.strip() for l in POP.read_text().splitlines() if l.strip()]
ok = fail = 0
for k, smi in enumerate(smis):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        print(f"[{k}] parse FAIL {smi[:50]}"); fail += 1; continue
    mh = Chem.AddHs(m)
    p = AllChem.ETKDGv3(); p.randomSeed = 42
    if AllChem.EmbedMolecule(mh, p) != 0:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(mh, p) != 0:
            print(f"[{k}] embed FAIL {smi[:50]}"); fail += 1; continue
    AllChem.MMFFOptimizeMolecule(mh, maxIters=800)
    conf = mh.GetConformer()
    sym = [a.GetSymbol() for a in mh.GetAtoms()]
    pos = np.array([list(conf.GetAtomPosition(i)) for i in range(mh.GetNumAtoms())])
    try:
        atoms = Atoms(symbols=sym, positions=pos, pbc=False)
        atoms.calc = TBLite(method="GFN2-xTB")
        BFGS(atoms, logfile=None).run(fmax=0.02, steps=300)
        fmax = float(np.abs(atoms.get_forces()).max())
        if not np.isfinite(atoms.get_positions()).all():
            raise ValueError("non-finite positions")
        json.dump({"sym": sym, "pos": atoms.get_positions().tolist(),
                   "smiles": smi, "fmax": fmax},
                  open(OUT / f"v{k:03d}_xtb.json", "w"))
        ok += 1
        print(f"[{k}] ok fmax={fmax:.3f} N={len(sym)}", flush=True)
    except Exception as e:
        print(f"[{k}] xTB FAIL {smi[:40]}: {e}", flush=True)
        fail += 1
print(f"DONE ok={ok} fail={fail}")
