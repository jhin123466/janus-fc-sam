# JANUS 起始种群设计 v4（2026-11-28）

> 以 2PACz 为原始出发点，按**取代修饰方式**拆成 8 条正交设计轴，构建 90 条种子的初始种群。
> 全部产物在 `seed_design_v4/`，可直接作为 `start_population` 喂给 `run_janus_fc_v3.py`。

---

## 0. 一句话结论

现有 76 条真值种子**全部是咔唑核**、3/6 位只覆盖 Ph/OMe/卤素、链长集中于 n=4（43 条）与 n=2（13 条），
GA 的探索方向因此被死死钉在一个小盒子里。v4 把它扩成 **4 种核 × 8 条设计轴 × 90 条种子**，
并把"设计种子"和"定义搜索空间"这两件事显式绑在一起（见 §3 的核心机制）。

---

## 1. 出发点：2PACz 的结构分解

```
        R₁ (3 位)                    结构参数       对应性质
          │                     ┌──────────────┬─────────────────────┐
    ┌─────┴─────┐               │ 锚定基团      │ 表面结合/能级钉扎    │
    │  咔唑核    │── N ─(CH₂)ₙ─P(=O)(OH)₂   │ 链长 n        │ 锚-核距离、偶极、堆积 │
    └─────┬─────┘               │ 3,6 取代 R    │ HOMO 主旋钮          │
        R₂ (6 位)               │ 2,7 取代      │ 位点异构耦合         │
                                │ 核的稠环扩展   │ 共轭面积、堆积       │
                                │ π 间隔基       │ 共轭连续性           │
                                └──────────────┴─────────────────────┘
```

**MeO-2PACz** = R₁=R₂=OMe（给体，HOMO −5.15 vs 2PACz −5.74，抬升 0.59 eV）
**4PACz** = 链长 n 由 2 → 4（HOMO −5.29，MW 303 vs 275）

这两个分子恰好示范了两条最有效的调节轴——给体取代和链长——所以 v4 以它们为模板展开。

---

## 2. 八条设计轴与规模

| 轴 | 设计意图 | 覆盖 | 条数 | MW 范围 | 与旧种子 maxTan |
|---|---|---|---|---|---|
| **A** 链长同系物 | 锚-核距离扫描（含 MeO-2PACz / MeO-4PACz 基准） | n = 1,2,3,4,5,6 + 3,6-二甲基对照 | 10 | 261–363 | 0.90 |
| **B** 3,6 对称取代 | HOMO 主旋钮：给体/受体/芳基/杂芳基/大给体 | OMe OEt SMe Me Et tBu NMe₂ NEt₂ OPh / CN CF₃ CHO COOMe SO₂Me / Ph An Naph Biphenyl Styryl / Furyl BThienyl Bfuryl Py / TPA Phenothiazine / **Br（补）** | **27** | 325–698 | 0.64 |
| **C** 2,7 对称取代 | 位点异构：2,7 与 3,6 的电子耦合不同 | OMe Me tBu Ph SMe NMe₂ CN CF₃ Thienyl Py / **OMe-n2（补）** | **11** | 303–458 | 0.60 |
| **D** 不对称推拉 | 给体-受体对 → 定向偶极（本项目的核心设计变量） | 12 组 (D,A) 对，双向排列 | 10 | 314–514 | 0.61 |
| **E** 杂芳基扩链 | 噻吩类共轭桥，窄带隙 + 强堆积 | EDOT（已证实高 PCE 的强给体） | 2 | 664–692 | 0.63 |
| **F** 稠环扩核 | 打破"咔唑唯一核"，扩共轭面积 | 苯并呋喃并咔唑 / 二苯并咔唑(4PADCB核) / 萘并咔唑 | 14 | 325–476 | 0.67 |
| **G** 支化/环状链 | 抗聚集、改变堆积与分子间距离 | iso / neo / 环戊基 / 环己基 | 8 | 303–403 | 0.56 |
| **H** π 键间隔基 | ★ 共轭连续性：σ 断共轭 vs 刚性 π 共轭 | 苯撑 / 联苯撑 / 3,6-双(乙炔基苯) | 8 | 323–734 | 0.81 |

**总计 90 条**，MW 261–734 Da，重原子 18–55，环数 3–9，cLogP 1.78–12.19。

---

## 3. ★ 核心机制：种子集同时定义搜索空间

这是本轮设计最重要的发现，之前没有显式处理过。

`fixed_core_v3.py:221-251` 的 `learn_whitelists()` 从**种子文件**学习两套白名单：

```python
SUBS, CHAINS, heavy_max = learn_whitelists(seed_smiles)   # 从种子学
def filt(smi):
    if n_branches[0] not in CHAINS: return False          # line 276
    if f not in SUBS: return False                        # line 298
```

**含义：种子文件里没出现过的取代基和链，GA 子代一律被 filter 拒掉。**
即初始种群 = 搜索空间的声明。

实测验证：把 v4 设计集单独拿去跑现有 filter，**172 条里只过 65 条**，拒因全部是
`chain-not-in-whitelist`（29）和 `sub-not-in-whitelist`（76）。并入学习源后：

| | 取代基 | 链 | heavy_cap | 通过率 |
|---|---|---|---|---|
| 旧种子（76） | 33 | 14 | 52 | — |
| **旧 ∪ v4 设计集** | **55** | **22** | **55** | 90/90 |

### 发轮时必须做的三件事

1. **传 `extra_smiles_file=learn_source_v4.txt`**（207 条），不要再用旧的 `fc_v3_extra_seeds.txt`
2. **`generation_size` ≥ 种子条数** —— `janus.py:109-113` 会按 fitness 排序截断到 `generation_size`，
   超出的种子被静默丢弃。设计集 90 条 → `gen_size` ≥ 90；并集 158 条 → ≥ 158
3. `--no-filter-seeds` 慎用 —— JANUS **本来就不对起始种群过 filter**（`janus.py` `__init__` 只做 sanitize→排序→截断），
   所以 90 条已在离线端过了一遍 filter，不会浪费

---

## 4. π 键设计（用户指定重点）

### 4.1 设计逻辑

π 键在这里有**两个完全不同的位置**，作用机制相反：

**位置一：N 到 P 之间（锚链的共轭连续性）**

| 间隔基 | SMILES 片段 | 化学意义 | 设计意图 |
|---|---|---|---|
| σ-烷基 | `CC` / `CCCC` | 完全断共轭 | 基线（2PACz / 4PACz） |
| 苯撑 | `c1ccc(P(=O)(O)O)cc1` | 共轭但刚性 | 锚定基与核电子耦合 |
| 联苯撑 | `c1ccc(-c2ccc(P)cc)cc2` | 长程共轭 | 锚远离核，独立取向 |
| 苯乙烯撑 | `C=Cc1ccc(P)cc1` | 扩展 π | 中间态 |

**位置二：3,6 位（核间共轭）**

| 桥 | 片段 | 设计意图 |
|---|---|---|
| 乙炔基苯 | `C#Cc1ccccc1` | 刚性线性 π 扩展，最大共轭长度 |
| 乙烯基苯 | `C=Cc1ccccc1` | 可旋转 π |
| 联苯 | `c1ccc(-c2ccccc2)cc1` | 柔性 π |

### 4.2 已剔除的"看起来对但化学上不对"的设计

设计阶段生成了 17 条 **N 直接连不饱和碳**的分子——即 **烯胺 / 炔胺**：

```
O=P(O)(O)C#Cn1c2ccccc2c2ccccc21     ← 炔胺，易水解
O=P(O)(O)C=Cn1c2ccccc2c2ccccc21     ← 烯胺，易聚合/水解
O=P(O)(O)C=C(n1c2ccccc21)P(=O)(O)O  ← 氰基乙烯撑烯胺
```

**为什么剔除**：咔唑 N 是芳香胺，其孤对电子参与芳香性。把 C=C / C#C 直接接在 N 上，
形成的是高度富电子的烯胺/炔胺，在潮湿/光照条件下易水解或聚合，**不可能作为可合成 SAM 候选**。
（这是 SMARTS `[#7]-[CX3]=[CX3]` / `[#7]-[CX2]#[CX2]` 命中项。）

**修正方案**：π 键设计改为接在**苯环上**（苯撑/联苯撑/苯乙烯撑），
即 N 先连苯撑、π 桥接在苯撑对位——这既保留了共轭设计意图，又避开了化学不稳定结构。
见 H 轴的 `N-phenylene-*` / `N-biphenylene-*`，以及 3,6 位的 `3,6-bis(ethynyl-Ph)-*`。

同样剔除的还有 2 条 **3,6-二硝基**（`[N+](=O)[O-]` 违反 filter 的中性要求）。

---

## 5. 化学稳定性复核

对 172 条全设计集跑风险子结构扫描：

| 子结构 | 命中 | 处置 |
|---|---|---|
| `[#7]-[CX3]=[CX3]` 烯胺 | 9 | **全部剔除**（含 N-苯乙烯撑） |
| `[#7]-[CX2]#[CX2]` 炔胺 | 6 | **全部剔除** |
| `[c]-[N+](=O)[O-]` 芳基硝基 | 2 | **剔除**（电荷规则） |
| `[NX3][CX3]=[CX3][CX3]=[OX1]` Michael 受体 | 0 | — |
| `[CX4]([OX2])[OX2]` 缩醛 | 0 | — |

**注意**：`N-biphenylene` 和 `N-phenylene` 通过 `N-C(芳基)` 连接，**不是烯胺**，安全。

---

## 6. 锚定基团可达性

按 `CONTEXT.md` 规则：锚必须从咔唑 N 出发、路径 ≤8 原子、中间仅 C/O。

实测 90 条全部合规：

| N→P 最短路径（含端点） | 条数 | 对应 |
|---|---|---|
| 3 | 1 | N-CH₂-P（n=1 甲基膦酸） |
| 4 | 40 | N-(CH₂)₂-P（2PACz 型） |
| 5 | 7 | — |
| 6 | 34 | N-(CH₂)₄-P（4PACz 型） |
| 7 | 1 | n=5 |
| 8 | 2 | n=6 |
| 10 | 3 | n=8/10 + 苯撑间隔基 |

---

## 7. 与 JANUS 的配合：为什么这样设计能起作用

JANUS 的探索靠**变异**（SELFIES 字符级操作）。种子决定了两件事：

1. **片段池**：`use_fragments=True` 时，从种子半径 3 原子环境抽片段拼进字母表 —— 种子越多样，片段池越丰富
2. **白名单**：`learn_whitelists()` 从种子学（见 §3）—— 种子没写过的结构，子代永远造不出

因此 v4 的每条设计轴都是**给 GA 开一条新的探索走廊**：
- B 轴给了 26 个 3,6 取代基，GA 可以在它们之间自由组合
- F 轴给了 3 个新核，GA 第一次有机会跳出咔唑
- H 轴给了苯撑/联苯撑间隔基，GA 可以探索锚-核共轭

---

## 8. 产物清单

| 文件 | 内容 | 用途 |
|---|---|---|
| `seeds_v4_round.txt` | **90 条**（最终出轮集） | `start_population` |
| `seeds_v4_round.csv` | 同上 + 30 列属性 | 审查/排序 |
| `seeds_v4_union.txt` | **158 条**（旧 76 ∪ 设计 90） | warm-start 版 |
| `learn_source_v4.txt` | **207 条** | `extra_smiles_file=` |
| `design_v4_annotated2.csv` | 172 条全设计集 + 风险标记 | 溯源 |
| `fig1_design_space.png` | MW–LogP 设计空间 | 直观检查覆盖 |
| `fig2_axis_representatives.png` | 8 轴 × 4 条代表结构 | 化学审查 |
| `fig3_axis_mw_heatmap.png` | 轴 × MW 分箱热图 | 分布均衡性 |

脚本（可重跑）：`builder.py`（核构造器）→ `design_seeds_v4.py`（设计集）→
`sanitize_v4.py`（风险）→ `anchor_check.py`（锚）→ `finalize_v4b.py` → `fix_final.py`

---

## 9. 发轮命令

```bash
# 1) 上传种子与学习源到 liu
scp seed_design_v4/{seeds_v4_round.txt,learn_source_v4.txt} liu:/mnt/sda/yml_sysu/sams_research/transformer_m_pcq400k/

# 2) 改 run_janus_fc_v3.py 两处
#    a) make_core_family_filter(..., extra_smiles_file=str(R/"learn_source_v4.txt"))
#    b) --generation-size 90 （或并集版 158）
#    c) 起始种群路径 -> seeds_v4_round.txt

# 3) 发车
python run_janus_fc_v3.py --out-dir unified_janus_fcv4_output \
    --generations 15 --generation-size 90
```

**发轮前必查**（沿用 `docs/janus_constraint_redesign_menu.md` §7）：
- [ ] `generation_size` ≥ 90（否则种子被静默截断）
- [ ] `extra_smiles_file` 已指向 `learn_source_v4.txt`
- [ ] 日志里 `[cf-filter] learned from 207 mols` 且 `55 substituents, 22 chains`
- [ ] 字母表仍用 `build_alphabet()`（含成环令牌，否则稠环核写不出）

---

## 10. 已知局限 / 下一步

1. **卤素轴本来就只缺 1 格** —— 上一版说"出轮集一条卤素都没有"是**误判**：3,6-diF/Cl/Br-n4 与 diF/Cl-n2 **一直就在旧种子里**（76 条种子），
   设计集里那 6 条有 5 条与旧种子 SMILES 完全相同，所谓"落选"根本不存在。卤素 × 链长网格上**唯一真缺口是 `3,6-diBr-n2`**，已补入（现 90 条）。
   另有 `3,6-diI-n2/n4` 在旧种子里（碘代物历史上 DFT 验证时被剔除，本轮不主动加）。
2. **E 轴只有 2 条** —— EDOT 分子量大（664–692 Da，重原子 40+），若 `heavy_cap=55` 收紧会被拒。建议 E 轴单独放宽 cap 或接受其低占比。
3. **选取策略偏向"中等新颖"** —— `select_v4.py` 按 `|maxTan − 0.55|` 排序取每块前 k 条，导致两类分子系统性落选：
   ① 与旧种子极像的（`maxTan > 0.85`，如 `2,7-diOMe-n2` —— 已补入）；
   ② 与旧种子极不像的（`maxTan < 0.45`，如 `cyclohexylMe-bare` 0.462、`2,7-tBu-n4` 0.923）。
   这是**有意的**（保证可合成性），但意味着"沿 2PACz 微调"这条保守路线在出轮集里被削弱了。
4. **cLogP 跨度 1.78–12.19 偏宽** —— 高 cLogP（>10）的分子（3,6-双乙炔基苯、EDOT）溶解性差，实际合成/涂布可能困难，但作为 GA 探索方向是可接受的先验。
5. **未做 HOMO/偶极的快速预估** —— v4 只做了结构设计，没有跑 TM/MACE 打分。建议出轮前先跑一遍 `scorer.warm()` 看 90 条的 fitness 分布，
   确认不会出现"全部偏靶"导致 GA 无梯度。

---

生成时间：2026-11-28 · 脚本与数据：`seed_design_v4/`