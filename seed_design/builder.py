# -*- coding: utf-8 -*-
"""builder.py — 通用种子构造器：核 -> N-烷基化 -> 指定位点官能化"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rdkit import Chem, RDLogger
from janusfc import filter as F
RDLogger.DisableLog("rdApp.*")

# 核母体（N-H 形式，不含取代）
CORES = {
    "carbazole":  "c1ccc2c(c1)[nH]c1ccccc12",
    "dibenzocarbazole": "[nH]1c2ccc3ccccc3c2c2c3ccccc3ccc21",        # 4PADCB 核
    "bfpcz":      "c1ccc2c(c1)[nH]c1cc3c(cc12)oc1ccccc13",
    "naphthocarbazole": "c1ccc2cc3c(cc2c1)[nH]c1ccccc13",            # 萘并咔唑
}

def _add_frag(rw, anchor_idx, frag_smi):
    f = Chem.MolFromSmiles(frag_smi)
    if f is None:
        raise ValueError("frag " + frag_smi)
    base = rw.GetNumAtoms()
    for a in f.GetAtoms():
        rw.AddAtom(Chem.Atom(a))
    for b in f.GetBonds():
        rw.AddBond(base + b.GetBeginAtomIdx(), base + b.GetEndAtomIdx(), b.GetBondType())
    rw.AddBond(anchor_idx, base + 0, Chem.BondType.SINGLE)
    return rw

def build(core_key, chain_smi, subs=()):
    """subs = ((label, frag_smi), ...) label 是 _analyze 的位点标签"""
    m = Chem.MolFromSmiles(CORES[core_key])
    if m is None: return None, "core-parse"
    nidx = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "N" and a.GetTotalNumHs() > 0]
    if not nidx: return None, "no-NH"
    rw = Chem.RWMol(m)
    n_at = rw.GetAtomWithIdx(nidx[0])
    n_at.SetNumExplicitHs(0)
    n_at.SetNoImplicit(True)
    rw.UpdatePropertyCache(strict=False)
    try:
        rw = _add_frag(rw, nidx[0], chain_smi)
    except ValueError as e:
        return None, str(e)
    used = set()
    for label, frag in subs:
        # 重新分析当前结构，找该标签下仍带 H 的芳香碳
        try:
            mm = rw.GetMol(); Chem.SanitizeMol(mm)
        except Exception as e:
            return None, "sanitize1:" + str(e)[:40]
        r = F._analyze(mm)
        if r is None: return None, "analyze-none"
        cand = [i for i, lab in r["labels"].items()
                if lab == label and i not in used
                and mm.GetAtomWithIdx(i).GetTotalNumHs() > 0
                and mm.GetAtomWithIdx(i).GetSymbol() == "C"]
        if not cand: return None, "no-site:" + label
        pick = cand[0]; used.add(pick)
        c_at = rw.GetAtomWithIdx(pick)
        c_at.SetNumExplicitHs(0)
        c_at.SetNoImplicit(True)
        rw.UpdatePropertyCache(strict=False)
        try:
            rw = _add_frag(rw, pick, frag)
        except ValueError as e:
            return None, str(e)
    try:
        out = rw.GetMol(); Chem.SanitizeMol(out)
    except Exception as e:
        return None, "sanitize2:" + str(e)[:40]
    return Chem.MolToSmiles(out), None

if __name__ == "__main__":
    print("== 核母体自检 ==")
    for k, v in CORES.items():
        m = Chem.MolFromSmiles(v)
        if m is None: print(f"  {k}: PARSE-FAIL"); continue
        r = F._analyze(m)
        print(f"  {k}: {Chem.MolToSmiles(m)}  rings={m.GetRingInfo().NumRings()}  core={r['core'] if r else None}")
        if r: print(f"      labels={sorted(set(r['labels'].values()))}")

    print("\n== 构造自检 ==")
    for core, chain, subs in [
        ("carbazole", "CCP(=O)(O)O", ()),
        ("carbazole", "CCCCP(=O)(O)O", (("3/6", "OC"), ("3/6", "OC"))),
        ("carbazole", "CCP(=O)(O)O", (("3/6", "OC"), ("3/6", "C#N"))),
        ("bfpcz", "CCCCP(=O)(O)O", ()),
        ("bfpcz", "CCCCP(=O)(O)O", (("d2", "OC"),)),
        ("dibenzocarbazole", "CCCCP(=O)(O)O", ()),
        ("naphthocarbazole", "CCCCP(=O)(O)O", ()),
    ]:
        smi, err = build(core, chain, subs)
        print(f"  {core:18s} {str(subs):40s} -> {smi if smi else 'ERR:'+str(err)}")