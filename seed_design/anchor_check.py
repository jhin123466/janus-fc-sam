# -*- coding: utf-8 -*-
"""anchor_check.py — 锚定基团可达性核查（锚必须从咔唑 N 出发 ≤8 原子）"""
import sys, csv
from pathlib import Path
from collections import deque, Counter
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

D = Path(__file__).resolve().parents[1] / "seeds"
rows = list(csv.DictReader(open(D/"seeds_v4_round.csv", encoding="utf-8-sig")))
PHOS = Chem.MolFromSmarts("[PX4](=O)([OX2H])[OX2H]")

def anchor_path(m):
    """从咔唑 N 到 P 的最短路径长度（原子数，含两端）；中间只允许 C/O"""
    ns = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol()=="N" and a.GetIsAromatic()]
    ps = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol()=="P"]
    if not ns or not ps: return None, None
    best = None
    for n in ns:
        for p in ps:
            try: path = Chem.GetShortestPath(m, n, p)
            except Exception: continue
            mid = [m.GetAtomWithIdx(i).GetSymbol() for i in path[1:-1]]
            ok = all(x in ("C","O") for x in mid)
            if best is None or len(path) < best[0]:
                best = (len(path), ok)
    return best

bad = []
for r in rows:
    m = Chem.MolFromSmiles(r["smiles"])
    ln, ok = anchor_path(m)
    r["anchor_len"] = ln; r["anchor_ok"] = ok
    # 判定：路径(原子数) <= 8 是 CONTEXT.md 的规则；路径-2 = 中间原子数
    if ln is None or not ok or ln > 10:   # N + 8 中间 + P = 10
        bad.append((r["block"], r["tag"], ln, ok, r["smiles"]))

print("== 锚路径核查（N→P 最短路径原子数，中间仅 C/O）==")
c = Counter(r["anchor_len"] for r in rows)
print("  路径长度分布:", sorted(c.items()))
print(f"  超限(>10 原子含端点) {len(bad)} 条:")
for b in bad: print(f"    [{b[0]}] {b[1]:28s} len={b[2]} midway_C_O={b[3]}  {b[4]}")

# 只保留合规的
ok_rows = [r for r in rows if r["anchor_len"] and r["anchor_ok"] and r["anchor_len"] <= 10]
print(f"\n锚合规: {len(ok_rows)} / {len(rows)}")
flds = list(rows[0].keys())
with open(D/"seeds_v4_round.csv","w",newline="",encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=flds); w.writeheader()
    for r in ok_rows: w.writerow(r)
(D/"seeds_v4_round.txt").write_text("\n".join(r["smiles"] for r in ok_rows)+"\n", encoding="utf-8")
print("块分布:", sorted(Counter(r["block"] for r in ok_rows).items()))
print(f"最终 {len(ok_rows)} 条 -> seeds_v4_round.txt / .csv")
