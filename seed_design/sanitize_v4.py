# -*- coding: utf-8 -*-
"""sanitize_v4.py — 化学稳定性复核：剔除/标注不稳定的 π 间隔基"""
import sys, csv
from pathlib import Path
from collections import Counter
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rdkit import Chem, RDLogger
from janusfc import filter as F
RDLogger.DisableLog("rdApp.*")

D = Path(__file__).resolve().parents[1] / "seeds"
rows = list(csv.DictReader(open(D/("design_v4_all_annotated.csv" if (D/"design_v4_all_annotated.csv").exists() else "design_v4_all.csv"), encoding="utf-8-sig")))

# 危险子结构：N 直接连 sp/sp2 不饱和碳（烯胺/炔胺/亚胺型，易水解/聚合）
RISK = {
    "ynamine(N-C#C)":   "[#7]-[CX2]#[CX2]",
    "enamine(N-C=C)":   "[#7]-[CX3]=[CX3]",
    "iminium-type":     "[#7+]=[CX3]",
    "N-C=C-C=O(Michael)":"[#7][CX3]=[CX3][CX3]=[OX1]",
    "acetal-like":      "[CX4]([OX2])[OX2]",
    "aryl-NO2":         "[c]-[N+](=O)[O-]",
    "disulfide":        "[SX2]-[SX2]",
}
patt = {k: Chem.MolFromSmarts(v) for k,v in RISK.items()}
for r in rows:
    m = Chem.MolFromSmiles(r["smiles"])
    hits = [k for k,p in patt.items() if p is not None and m.HasSubstructMatch(p)]
    r["risk"] = ";".join(hits)

print("== 风险子结构命中 ==")
for k,v in Counter(x for r in rows for x in (r["risk"].split(";") if r["risk"] else [])).most_common():
    print(f"  {v:3d}  {k}")
flagged = [r for r in rows if r["risk"]]
print(f"\n共 {len(flagged)} 条带标记")
for r in flagged[:25]:
    print(f"  [{r['block']}] {r['tag']:30s} {r['risk']:22s} {r['smiles']}")

with open(D/"design_v4_annotated2.csv","w",newline="",encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    for r in rows: w.writerow(r)
print("\n-> design_v4_annotated2.csv")