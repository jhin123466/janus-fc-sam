# -*- coding: utf-8 -*-
"""fix_final.py — 剔除 mixed-sites 冲突 + 标注并集中被拒的旧种子"""
import sys, csv
from pathlib import Path
from collections import Counter
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rdkit import Chem, RDLogger
from janusfc import filter as F
RDLogger.DisableLog("rdApp.*")

D = Path(__file__).resolve().parents[1] / "seeds"
filt, _, _ = F.make_core_family_filter(str(D/"learn_source_v4.txt"), verbose=False)

# 1) 出轮集：剔除 filter 拒的
rows = list(csv.DictReader(open(D/"seeds_v4_round.csv", encoding="utf-8-sig")))
keep = [r for r in rows if filt(r["smiles"])]
rej = [r for r in rows if not filt(r["smiles"])]
print(f"出轮集 {len(rows)} -> {len(keep)}（剔除 {len(rej)}）")
for r in rej: print("   REJ:", r["block"], r["tag"], r["smiles"])

flds = list(rows[0].keys())
with open(D/"seeds_v4_round.csv","w",newline="",encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=flds); w.writeheader()
    for r in keep: w.writerow(r)
(D/"seeds_v4_round.txt").write_text("\n".join(r["smiles"] for r in keep)+"\n", encoding="utf-8")

# 2) 并集：旧种子中被 filter 拒的单独标注（JANUS 不过 filter，可保留但要知情）
OLD = [str(Path(__file__).resolve().parents[1]/"seeds/legacy/fc_seeds68.txt"),
       str(Path(__file__).resolve().parents[1]/"seeds/legacy/fc_v3_extra_seeds.txt")]
old = []
for f in OLD: old += [l.strip() for l in open(f) if l.strip()]
old = list(dict.fromkeys(old))
sel = [r["smiles"] for r in keep]
union = list(dict.fromkeys(old + sel))
(D/"seeds_v4_union.txt").write_text("\n".join(union)+"\n", encoding="utf-8")
bad_old = [s for s in old if not filt(s)]
print(f"\n并集 {len(union)} 条；其中旧种子被现 filter 拒 {len(bad_old)} 条（JANUS 不过滤起始种群，保留但知情）")
for b in bad_old: print("   old-REJ:", b)

print(f"\n== 最终 ==")
print(f"  出轮集(设计)  seeds_v4_round.txt : {len(keep)} 条  gen_size 须 >= {len(keep)}")
print(f"  并集(warm)    seeds_v4_union.txt : {len(union)} 条  gen_size 须 >= {len(union)}")
print(f"  学习源        learn_source_v4.txt: 207 条")
print(f"  块分布: {sorted(Counter(r['block'] for r in keep).items())}")
