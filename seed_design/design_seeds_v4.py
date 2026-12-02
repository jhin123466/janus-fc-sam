# -*- coding: utf-8 -*-
"""design_seeds_v4.py — JANUS 起始种群设计 v4（2026-11-28）

八条正交设计轴，每条轴 = GA 一个可探索方向：
  A 链长同系物        n = 1..10（σ 间隔，控制锚-核距离）
  B 3,6 对称取代     给体 / 受体 / 芳基 / 杂芳基（HOMO 调节主旋钮）
  C 2,7 对称取代     位点异构（与 3,6 的电子耦合不同）
  D 不对称推拉       给体-受体对（定向偶极）
  E 杂芳基扩链       噻吩/苯并噻吩/呋喃/吡啶桥
  F 稠环扩核         苯并呋喃并咔唑 / 二苯并咔唑 / 萘并咔唑
  G 支化链型         iso / neo（抗聚集、改变堆积）
  H π 键系列         ★ 共轭 vs 断共轭的间隔基（C=C / C#C / 苯撑 / 苯乙烯撑 / 氰基乙烯撑）
"""
import sys, csv, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
sys.path.insert(0, str(Path(__file__).parent))
from builder import build, CORES
RDLogger.DisableLog("rdApp.*")

OUT = Path(__file__).resolve().parents[1] / "seeds"

# ---------------- 轴 A：链长 ----------------
CHAIN = {1:"CP(=O)(O)O", 2:"CCP(=O)(O)O", 3:"CCCP(=O)(O)O", 4:"CCCCP(=O)(O)O",
         5:"CCCCCP(=O)(O)O", 6:"CCCCCCP(=O)(O)O", 8:"CCCCCCCCP(=O)(O)O",
         10:"CCCCCCCCCCP(=O)(O)O"}

# ---------------- 取代基库 ----------------
SUBS = {
    # 给体
    "OMe":"OC", "OEt":"OCC", "OPEG2":"OCCOC", "SMe":"SC", "Me":"C", "Et":"CC",
    "tBu":"C(C)(C)C", "NMe2":"N(C)C", "NEt2":"N(CC)CC", "OPh":"Oc1ccccc1",
    # 弱给体/共轭
    "Ph":"c1ccccc1", "An":"c1ccc(OC)cc1", "Naph":"c1ccc2ccccc2c1",
    "Biphenyl":"c1ccc(-c2ccccc2)cc1", "Styryl":"C=Cc1ccccc1",
    # 受体
    "CN":"C#N", "CF3":"C(F)(F)F", "F":"F", "Cl":"Cl", "Br":"Br",
    "NO2":"[N+](=O)[O-]", "CHO":"C=O", "COOMe":"C(=O)OC", "SO2Me":"S(C)(=O)=O",
    # 杂芳基
    "Thienyl":"c1ccsc1", "BThienyl":"c1cc2ccccc2s1", "Furyl":"c1ccoc1",
    "Bfuryl":"c1cc2ccccc2o1", "Py3":"c1cccnc1", "Py4":"c1ccncc1",
    "EDOT":"c1cc2sc3ccsc3c2s1",
    # 大给体
    "TPA":"N(c1ccccc1)c1ccccc1",
    "Phenothiazine":"N1c2ccccc2Sc2ccccc21",
}

# ---------------- 轴 H：π 键间隔基（N 到 P 之间的桥） ----------------
PI_SPACERS = {
    "sigma-C2":      ("断共轭 n=2", "CCP(=O)(O)O"),
    "sigma-C4":      ("断共轭 n=4", "CCCCP(=O)(O)O"),
    "vinyl-E":       ("C=C 反式共轭", "C=C/P(=O)(O)O"),
    "vinyl-Z":       ("C=C 顺式共轭", "C=CP(=O)(O)O"),
    "cyanoVinyl":    ("C=C(CN) 吸电子π", "C(=CC#N)P(=O)(O)O"),
    "ethynyl":       ("C#C 刚性共轭", "C#CP(=O)(O)O"),
    "butadiynyl":    ("C#C-C#C 长共轭", "C#CC#CP(=O)(O)O"),
    "phenylene":     ("苯撑 π 间隔", "c1ccc(P(=O)(O)O)cc1"),
    "styrene":       ("苯乙烯撑 π 扩展", "C=Cc1ccc(P(=O)(O)O)cc1"),
    "biphenylene":   ("联苯撑 π 长程", "c1ccc(-c2ccc(P(=O)(O)O)cc2)cc1"),
    "thienylene":    ("噻吩撑 π 间隔", "c1cc(C(=O)O)s1"),   # 备用
}
# π 间隔基里带 P 的才合用
PI_ANCHOR = {k:v for k,v in PI_SPACERS.items() if "P(=O)" in v[1]}

BLOCKS = []
def add(block, axis, tag, core, chain, subs=()):
    BLOCKS.append(dict(block=block, axis=axis, tag=tag, core=core, chain=chain, subs=list(subs)))

# ---- A 链长（裸核 + 3,6-二甲基参照） ----
for n in CHAIN:
    add("A","chain-length",f"n{n}-bare","carbazole",CHAIN[n])
for n in [2,4,6]:
    add("A","chain-length",f"n{n}-diMe","carbazole",CHAIN[n],[("3/6","C"),("3/6","C")])

# ---- B 3,6 对称取代（n=2 与 n=4 双链） ----
B_SET = ["OMe","OEt","OPEG2","SMe","Me","Et","tBu","NMe2","NEt2","OPh",
         "Ph","An","Naph","Biphenyl","Styryl","CN","CF3","F","Cl","Br",
         "NO2","CHO","COOMe","SO2Me","Thienyl","BThienyl","Furyl","Bfuryl",
         "Py3","Py4","TPA","Phenothiazine"]
for n in [2,4]:
    for k in B_SET:
        add("B",f"site36-{k}",f"3,6-{k}-n{n}","carbazole",CHAIN[n],[("3/6",SUBS[k]),("3/6",SUBS[k])])

# ---- C 2,7 对称取代 ----
for n in [2,4]:
    for k in ["OMe","Me","tBu","Ph","SMe","NMe2","CN","CF3","Thienyl","Py3"]:
        add("C",f"site27-{k}",f"2,7-{k}-n{n}","carbazole",CHAIN[n],[("2/7",SUBS[k]),("2/7",SUBS[k])])

# ---- D 不对称推拉 ----
PP = [("OMe","CN"),("NMe2","CN"),("OMe","Ph"),("NMe2","Ph"),("SMe","CF3"),
      ("OMe","CHO"),("Me","CN"),("Ph","CN"),("TPA","CN"),
      ("OMe","Thienyl"),("NMe2","TPA")]
for n in [2,4]:
    for d,a in PP:
        add("D",f"pushpull-{d}/{a}",f"3-{d}_6-{a}-n{n}","carbazole",CHAIN[n],[("3/6",SUBS[d]),("3/6",SUBS[a])])
        add("D",f"pushpull-{a}/{d}",f"3-{a}_6-{d}-n{n}","carbazole",CHAIN[n],[("3/6",SUBS[a]),("3/6",SUBS[d])])
# 2,7 推拉 + 3,6 推拉混合（位点正交）
for n in [2,4]:
    add("D","pushpull-2,7","3,6-diOMe_2,7-diCN-n%d"%n,"carbazole",CHAIN[n],
        [("3/6","OC"),("3/6","OC"),("2/7","C#N"),("2/7","C#N")])

# ---- E 杂芳基扩链（双向） ----
for n in [2,4]:
    for k in ["Thienyl","BThienyl","Furyl","Bfuryl","Py3","Py4","EDOT"]:
        add("E",f"hetero-{k}",f"3,6-di{k}-n{n}","carbazole",CHAIN[n],[("3/6",SUBS[k]),("3/6",SUBS[k])])

# ---- F 稠环扩核 ----
for core_key, cname in [("bfpcz","BFPCz"),("dibenzocarbazole","DBCz"),("naphthocarbazole","NCz")]:
    for n in [2,3,4,6]:
        add("F",f"core-{cname}",f"{cname}-n{n}",core_key,CHAIN[n])
for n in [2,4]:
    for k in ["OMe","Ph","CN","Thienyl"]:
        add("F",f"core-BFPCz-sub",f"BFPCz-d2-{k}-n{n}","bfpcz",CHAIN[n],[("d2",SUBS[k])])

# ---- G 支化/环状链 ----
BR = {"isopropyl":"CC(C)CP(=O)(O)O","isobutyl":"CC(C)CCP(=O)(O)O",
      "neopentyl":"CC(C)(C)CP(=O)(O)O","cyclopentylMe":"C1(CCCC1)CP(=O)(O)O",
      "cyclohexylMe":"C1(CCCCC1)CP(=O)(O)O"}
for k,v in BR.items():
    add("G","branch-chain",f"{k}-bare","carbazole",v)
    add("G","branch-chain",f"{k}-3,6-diOMe","carbazole",v,[("3/6","OC"),("3/6","OC")])

# ---- H π 键间隔基（★ 用户指定轴） ----
for k,(desc,ch) in PI_ANCHOR.items():
    add("H",f"pi-{k}",f"N-{k}-bare","carbazole",ch)
    add("H",f"pi-{k}",f"N-{k}-3,6-diOMe","carbazole",ch,[("3/6","OC"),("3/6","OC")])
    add("H",f"pi-{k}",f"N-{k}-3,6-diTPA","carbazole",ch,[("3/6",SUBS["TPA"]),("3/6",SUBS["TPA"])])
# 3,6 位的 π 桥（核间共轭）
for k in ["ethynyl","vinyl-E","phenylene"]:
    frag = {"ethynyl":"C#Cc1ccccc1","vinyl-E":"C=Cc1ccccc1","phenylene":"c1ccc(-c2ccccc2)cc1"}[k]
    for n in [2,4]:
        add("H",f"pi-bridge-{k}",f"3,6-bis({k}-Ph)-n{n}","carbazole",CHAIN[n],[("3/6",frag),("3/6",frag)])

# ---------------- 生成 ----------------
rows, seen, fails = [], {}, []
for b in BLOCKS:
    smi, err = build(b["core"], b["chain"], b["subs"])
    if smi is None:
        fails.append((b["tag"], err)); continue
    m = Chem.MolFromSmiles(smi)
    if m is None: fails.append((b["tag"],"mol-none")); continue
    if smi in seen:
        seen[smi]["alias"].append(b["tag"]); continue
    rec = dict(b); rec["smiles"] = smi; rec["alias"] = []
    rec["heavy"] = m.GetNumHeavyAtoms()
    rec["mw"] = round(Descriptors.MolWt(m),1)
    rec["clogp"] = round(Crippen.MolLogP(m),2)
    rec["rings"] = rdMolDescriptors.CalcNumRings(m)
    rec["hbd"] = rdMolDescriptors.CalcNumHBD(m)
    rec["tpsa"] = round(rdMolDescriptors.CalcTPSA(m),1)
    rec["rotb"] = rdMolDescriptors.CalcNumRotatableBonds(m)
    rec["fsp3"] = round(rdMolDescriptors.CalcFractionCSP3(m),3)
    rec["n_arom"] = rdMolDescriptors.CalcNumAromaticRings(m)
    rows.append(rec); seen[smi]=rec

print(f"设计 {len(BLOCKS)} -> 唯一 {len(rows)}（构造失败 {len(fails)}）")
for t,e in fails[:15]: print("   FAIL", t, e)

def dump(path, fields):
    with open(path,"w",newline="",encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            r2 = dict(r); r2["alias"]=";".join(r["alias"])
            r2["subs"]="|".join(f"{l}:{f}" for l,f in r["subs"])
            w.writerow({k:r2.get(k) for k in fields})
dump(OUT/"design_v4_all.csv",
     ["block","axis","tag","smiles","heavy","mw","clogp","rings","n_arom","hbd","tpsa","rotb","fsp3","subs","alias","core","chain"])
(OUT/"design_v4_all.txt").write_text("\n".join(r["smiles"] for r in rows)+"\n", encoding="utf-8")

from collections import Counter
print("[块]", sorted(Counter(r["block"] for r in rows).items()))
print("[重原子]", min(r["heavy"] for r in rows), "-", max(r["heavy"] for r in rows))
print("[MW]", min(r["mw"] for r in rows), "-", max(r["mw"] for r in rows))