# JANUS 分子生成 · 全工作流总文档

> 更新：2026-12-02｜覆盖 2026-08-03 → 2026-11-28 全部 JANUS 相关轮次
>
> **阅读提示（公开仓库版本）**：文中出现的 `C:\00_lym\...`、`/public/home/lym/...`、
> `tmp/...` 等路径是**原始项目树**的痕迹，用于追溯证据来源，不代表本仓库的目录结构；
> 对应关系见 `README.md` §5。模型权重与部分枚举脚本不在本仓库（见 README §6）。
> 上游日志：`WORKLOG/04-分子生成与筛选.md`（生成/约束侧）+ `WORKLOG/05-DFT计算与代理模型.md`（fitness/代理模型侧）
> 本文是**唯一汇总视图**。单轮细节仍以 WORKLOG 条目为准，本文不复制参数讨论过程，只固化「架构 + 台账 + 结论 + 坑 + 资产」。

---

## 1. 一句话

> 用 **JANUS（Aspuru-Guzik 组开源并行回火 GA）** 做**固定核约束的 SAM 分子逆向设计**：
> 硬 filter 锁死"合法的 SAM 化学空间"，软 fitness 用**两个自训练代理模型（Transformer-M 头 HOMO + MACE 偶极）**导航，产物最后必须过 **xTB→G16 DFT 闸**。

这不是"跑个 GA"，而是**四层工程**：约束层（写死的化学常识）→ 打分层（代理模型）→ 执行层（GA/枚举 + HPC）→ 验证层（DFT + 图结构还原）。

---

## 2. 四层架构

```
                    ┌─────────────────────────────────────────┐
   L1 约束层        │  fixed_core*.py   make_core_family_filter │  生死判定：进不进种群
   （RDKit 规则）    │  + SELFIES 字母表白名单                   │
                    └─────────────────────────────────────────┘
                    ┌─────────────────────────────────────────┐
   L2 打分层        │  unified_scorer.py → liu_scorer.py        │  排名：谁排前面
   （两个代理模型）  │  TM-FT(HOMO) × MACE(偶极) × SA × 亲缘度   │
                    └─────────────────────────────────────────┘
                    ┌─────────────────────────────────────────┐
   L3 执行层        │  JANUS GA（run_janus_*.py + *.slurm）     │  产出候选
   （GA / 枚举）     │  或 确定性枚举（build_enum_*.py）         │
                    └─────────────────────────────────────────┘
                    ┌─────────────────────────────────────────┐
   L4 验证层        │  DFT：ETKDG → GFN2-xTB → G16 B3LYP/def2-SVP│ 真值复核
                    │  + 图结构还原 img→OCSR→SMILES             │
                    └─────────────────────────────────────────┘
```

**核心教训一句话**：**L1 决定成败，L2 只是排序，L4 才作数**。历史上 3 次翻车都发生在 L1（约束漏洞/参数死代码），不是 L2 不准。

---

## 3. 各层组件清单

### L1 约束层

| 文件 | 职责 | 状态 |
|---|---|---|
| `03_mol_generate/fc_v3/fixed_core_v3.py` | **核家族 filter**：核注册表（咔唑 / 苯并呋喃并咔唑 BFPCz）+ 位点编号 + 取代基/链白名单自动学习 + 硬禁令 | ✅ 在（权威版） |
| `fixed_core.py` / `fixed_core_v2.py` / `core_lib.py` | 一代（咔唑）/ 二代（+DCB 核）版 | ❌ tmp 已清，仅存在 liu/HPC 机器上 |
| `liu_scorer.py: make_filter()` | 早期通用 filter（锚身份 + 锚链纯净 + 烯胺 + 电荷 + 环数） | ✅ 在 `scratch/fc1_stage/` |
| `docs/janus_liu_constraints.md` | 上述 filter 规则的逐条权威文档 | ✅ 在 |
| `docs/janus_constraint_redesign_menu.md` | 17 个构造参数 + 7 处源码级改点 + 4 套配方 | ✅ 在 |

**硬约束（任一不过即拒）**：
1. 恰好一个锚：单膦酸二酸 `[PX4](=O)([OX2H])[OX2H]` 或单 COOH，不混搭、不多 P、无裸 P
2. 锚 → 骨架只能经 C 连接；锚链中间原子只 C/O
3. 全分子禁令：P=C / P#C / P-N / O-O / **O-Cl（liu4 漏洞）** / 碳酸酯 / 膦酸酯 / 烯胺
4. 中性、环数 ≤10、重原子 ≤ 核上限（咔唑 45 / BFPCz 53）
5. 位点：咔唑只 3/6、2/7（禁 1/8、4/5）；BFPCz 全部非稠合环碳
6. 取代基与 N-链**必须在白名单内**

**★ 机制级事实（11-28 确立，最重要的一条）**：
> **种子集同时定义搜索空间。** `learn_whitelists()` 从种子文件反推 `SUBS` / `CHAINS`，
> 子代取代基必须在该白名单里。实测：172 条新设计单跑旧 filter 只过 65 条（拒因全是
> `chain-not-in-whitelist` / `sub-not-in-whitelist`）；并入学习源后 88/88 全过，
> 白名单从 33→55 取代基、14→22 链。→ **想扩空间，先扩种子**，不是先调 fitness。

**次要机制事实**：
- `janus.py:109-113` 起始种群按 fitness 排序后**截断到 `generation_size`**，超出静默丢弃 → `gen_size ≥ 种子数`
- JANUS **从不对起始种群过 filter**（种子只 sanitize）→ 种子管护必须人工做
- 垃圾的根源是 `mutate_sf` 默认用全语义字母表（~70 令牌，含带电 explode 态、裸 S/P）→ **`alphabet=` 是官方治理入口**

### L2 打分层

| 文件 | 职责 |
|---|---|
| `scratch/fc1_stage/unified_scorer.py`（22.7 KB） | 引擎：TM 加载 + MACE 加载 + ETKDG 构象（共用）+ SA + 对称判据；`_lazy_init()` / `_smiles_to_conformer()` / `_make_tm_item()` / `_symmetry_bonus()` |
| `scratch/fc1_stage/liu_scorer.py`（15 KB） | HPC 版 fitness 组合：FT 头 HOMO 批推 + MACE 偶极仿射校准 + SA + 新颖性罚分 + `make_filter()` |
| `scratch/sams_ws_sync/unified_scorer_hpc.py` | 工作站适配版（numpy shim + 路径重定向）——**不可与 HPC 版混用**，混用会静默 fitness=−1 |
| `scratch/fc1_stage/smoke_fc1.py` / `test_fc4b.py` | 发轮前烟测（必跑） |

**fitness（五因子乘积，liu 轮定版）**：

```
fitness = f_HOMO × f_dip × f_SA × f_sym × f_novelty

f_HOMO    = Gauss(HOMO_FT; −5.35 ~ −5.6 eV 可调, σ 0.15)      # TM + FT 微调头
f_dip     = 带内 1.0 / 带外 DIPOLE_OUT（阶梯，非高斯）          # MACE + 仿射校准
f_SA      = SA ≤3 → 1；3–5 线性降；≥5 → 0
f_sym     = 3,6 对称 → 1.02，否则 1.0（软加分，不是硬门）
f_novelty = Tanimoto(Morgan2/2048) > 0.85 → 线性罚至 0.3
```

**模型口径（关键，混用即错）**：
| 量 | 模型 | 口径 / 误差 |
|---|---|---|
| HOMO | Transformer-M SAM-domain + FT 微调头（`tm_homo_ft_head.pt`） | 39 真值 MAE **0.048 eV**；Top20 MAE 0.107、**bias +0.083（系统性偏浅）** |
| 偶极 | MACE-OFF23 SAM-domain dipole FT + 仿射校准 `dip = 0.54×MACE + 2.01` | MAE **1.10–1.22 D**、bias −0.67、离群 ±2~3.8 D → **只可信"带内/带外"，不可信排序** |
| SA | RDKit `sascorer` | **必须 `RemoveHs`**，含氢打分虚高 3×（曾三处藏身，导致 fitness 恒 0） |
| 新颖性参考库 | 188 真值 + 6 商品化 = 194 条 `known_mols_fps.joblib` | Morgan2 2048 |

### L3 执行层

| 路线 | 入口 | 何时用 |
|---|---|---|
| GA（固定核） | `run_janus_fc_v3.py`（核家族版，权威）、`scratch/fc1_stage/run_janus_fc1.py`、`run_janus_fc4b_h56.py` 等历史入口 | 邻域精修 / 跳出语法盒 |
| GA（无约束 POC） | `tmp/janus_poc_20260803/run_janus_{local,hpc,unified,dipole}_*.py` | 08-xx 早期探索，已废 |
| 确定性枚举 | `build_enum_*.py` + `rank_enum_*.py`（**已随 tmp 清理丢失**，逻辑见 `docs/enum_r1_report.md` / `dcb_core_extension_20260911.md` / `meoph_anchor_round_20260911.md`） | **产量主力** |
| 种子设计 | `seed_design_v4/`（7 个可重跑脚本，全流程 ~10 秒） | 每轮开工第一步 |
| HPC 提交 | `*.slurm`（gpu 分区 / 1 卡 / 8 核 / **`--mem=80G`** / 12h） | — |

### L4 验证层

| 文件 | 职责 |
|---|---|
| `scratch/fc1_stage/verify_run.sh` | 自包含流水线：SMILES → ETKDG → GFN2-xTB 几何 → G16 B3LYP/def2-SVP 单点（12 worker）→ 自动提取 `verify_results.csv` |
| `scratch/fc1_stage/xtb_opt_verify.py` / `extract_verify.py` | 两段实现 |
| 图结构还原 | 文献/PPT 里的结构图 → OCSR → SMILES → 进 DFT（09-24 起用于 E 系列） |

**DFT 闸的实测效力**：fc3 代理双中 40% → **DFT 只 4/20 实锤**；原因 = MACE 偶极噪声，不是 HOMO 不准。

---

## 4. 轮次台账

| # | 日期 | 轮次 | 路线 | 作业号 | 空间/规模 | 结果 |
|---|---|---|---|---|---|---|
| 0 | 08-03~08-20 | POC | GA 无核约束 | 12493 / 12503 / 12506 / 12511 / 12917 / 13020 | 1680–2352 枚举 + 90 种子 GA | 跑通链路；12506 收敛 Gen13 fitness 0.9995；锚位点 bug 修复 |
| 1 | 08-30~09-02 | liu1–liu4 | GA scaffold-open | — | 188 真值种子，20 代 4.04 h | **liu4 整轮作废**：`anchor_chain_pure` 死参数 → 终代 43% O-Cl 污染 |
| 2 | 09-02 | enum r1 | 枚举 | — | 294 = 6 链 ×(裸核+24×2 位点对) | **双中 28%**；从零精确重建 **39 个文献真值**；FT vs DFT MAE 0.048 |
| 3 | 09-03/04 | fc1 / fc2 | GA 固定核+对称硬门 | 13239 / 13243 | 68 种子 | 12h 都死在 Gen0；并集 106→83，**双中 16%**；通过率被压到 0.05%→0.0002% |
| 4 | 09-05 | fc3 | 对称降为软加分 | 13256 | 68 种子 | 7 代，**双中 40%**，Top20 全新分子；DFT 20/20 → **4 实锤** |
| 5 | 09-07 | fc4 → fc4b | 偶极松带 + 禁 N-CH₂-P | 13461(killed) / 13462 | 50 种子 | 10 代 393 打分，**松带 49% / 严带 37%**；Top1 = 6-F/7-Me 丁基膦酸 |
| 6 | 09-09 | fc4b DFT | 验证 | — | 15 分子 | **2 实锤**（其中 1 个与 fc3 实锤同分子 = 跨轮交叉验证） |
| 7 | 09-11 | DCB 扩核 | 枚举 | — | **582** = 6 链 ×(裸核+4 位点对×24) | **双中 24.4%（142）**；目标分子 4PADCB 被复现；4,10 位点产量最高 |
| 8 | 09-11 | MeOph 锚定 | 枚举 | — | **858** = 6 链 ×3 模式×24 | **双中 20.9%**；母体 #1 fitness 1.0000；顺手修掉工作站 SA 含氢 bug |
| 9 | 09-17 | 酸碱性描述符 | 批处理 | — | 1440 分子 | 全部单膦酸二酸；pKa₁ 只随 N-链型变；与甜带目标**正交** |
| 10 | 09-22~23 | 4PACz 蓝本 | 枚举复用 + GA 双臂 | 14202/14205/14206/14211 | 858 空间重排 + 68 种子 | 双中 **179（新 169）**；Top1 = 6-F+丙基链（−5.604/3.35）；GA 独立收敛到同分子 |
| 11 | 09-24~09-30 | E/B/D 系列 | 图→OCSR→DFT | — | 10+ 单分子 | E4_H / E3_Th / B1 / B2 / E8_Cl 双中；E0_Br-BFCz 偶极 4.55 超上限 |
| 12 | 11-28 | **起始种群 v4** | 种子设计（非出轮） | — | **90 出轮 / 172 设计 / 207 学习源** | 8 条正交设计轴；白名单 33→55；**90/90 全过 filter**（已复现验证） |
| 13 | 待发 | fc_v3 核家族轮 | GA（BFPCz 入场） | — | ≥90 | 入口已就绪（`run_janus_fc_v3.py`），字母表已放宽，**未确认已出轮** |

**效率对照（同一 12h 预算）**：
```
fc1/fc2 严格对称 GA   16% 双中（12h 跑不完 1 代）
枚举 r1               28% 双中（秒级全排）
fc3 松弛 GA           40% 双中（12h / 7 代）
fc4b 松带 GA          49% 双中（12h / 10 代）
```

---

## 5. 结论（已固化的判断，别再重跑验证）

1. **枚举 > GA**（固定核 + 白名单这类语法封闭问题上）：成本、完备性、可审计性全面胜出。GA 保留两个**专用**角色：① 越界探测（fc3 Top20 里 4 个稠环延伸核是枚举语法外的发现）② 邻域精修。
2. **对称硬门是纯产量税**：16% → 40%（去掉硬门）。而且会误杀 25/188（13%）用户真值 → 只能是软加分。
3. **偶极硬带也是产量税**：严格 37% vs 松带 49%。且 MACE 偶极是噪声级（MAE 1.1–1.2 D）→ 只用带内/带外。
4. **`is_known` 新颖性罚分防不住化学荒诞**：O-Cl 分子 Tanimoto 只 0.35–0.74，从不触发罚分 → **化学素养只能靠 filter 硬规则**。
5. **代理双中率系统性虚高**：40% 代理 → 20% DFT（4/20）。所以任何"我们生成了 N 个双中分子"的说法都必须标口径。
6. **甜带的结构规律**：HOMO 第一旋钮 = 3,6 取代基电子效应；链型第二旋钮（±0.1–0.3 eV）；偶极由对称性 + 卤素分布控制。**2,7 位是文献欠开发空间**（真值仅 11 实例）。
7. **2PACz 微调路线的最保守遗漏 = 2,7-diOMe-n2**（MeO-2PACz 的位点异构体），已补进 v4。

---

## 6. 坑清单（每条都烧过算力）

| # | 坑 | 症状 | 修法 |
|---|---|---|---|
| 1 | `anchor_chain_pure` 死参数 | 整轮 4h 白跑，终代 43% O-Cl | 硬约束独立成层，发轮前跑 filter 单测 |
| 2 | SA 用含氢分子打分 | fitness 恒 0（乘法型 fitness 的零因子） | `sascorer.calculateScore(Chem.RemoveHs(mol))`；烟测打印每个因子 |
| 3 | MACE TorchScript 无 CPU 回落 | `CUDA_VISIBLE_DEVICES=""` 必崩（e3nn jit 要 GPU） | 别在无 GPU 时跑 scorer |
| 4 | GPU 被占 → OOM → fitness −1 | 选择压力被静默污染 | 打印 cache 的 `error` 字段；fit=−1 必查 |
| 5 | 工作站/HPC scorer 版本混用 | 静默 fitness −1、GPU 0% | 换平台必须核对 scorer 版本（工作站版 vs HPC 版） |
| 6 | 种子集 = 搜索空间 | 新设计全被白名单拒 | 扩种子 → 重学白名单 |
| 7 | 生成规模 > `generation_size` | 种子被静默截断丢弃 | `gen_size ≥ len(seeds)` |
| 8 | 起始种群不过 filter | 不合规种子占名额不繁殖 | 人工预过滤 |
| 9 | slurm 漏传参数 / 路径 CRLF | 17s 即 FAILED | 提交前 dry-run；`sed -i "s/\r$//"` |
| 10 | 单侧共轭延伸是 FT 的盲区 | HOMO 被高估 +0.19~0.29 eV | 该类分子必 DFT |
| 11 | 对称双取代把同一片段实例键到两位点 | 生成桥连"合法"分子 | 每位点独立片段拷贝 + 邻居原子不同检查 |
| 12 | 亲缘度奖励压垮开发相 | 5.5h 卡在 Gen0 | 该 fitness 别直接跑满 20 代 |
| 13 | 字母表误删 `[S]`/`[=S]`/`[#S]` | 以为是"裸硫垃圾令牌"，实际 `[S]` 就是硫原子 → 3,6-二噻吩基等含硫取代基**永远变异不出来**，与种子集里明明有噻吩自相矛盾（可能也是 fc1/fc2 通过率低的一个叠加因素） | 只删带电 expl 态 / `[I]` / Branch3；`[S]` 必须保留（`janusfc/alphabet.py` 已修，含回归测试） |

---

## 7. 代码资产现状（决定能上传什么）

| 资产 | 位置 | 可用性 |
|---|---|---|
| `fixed_core_v3.py` | `03_mol_generate/fc_v3/` | ✅ 权威，**已验证 90/90 种子通过** |
| `run_janus_fc_v3.py` | 同上 | ✅ 可用，路径写死 liu 机器（需参数化） |
| `fc_v3_extra_seeds.txt` | 同上 | ✅ |
| `liu_scorer.py` / `unified_scorer.py` | `C:\00_lym\scratch\fc1_stage\` | ✅ 可用，路径写死 HPC（需参数化） |
| `unified_scorer_hpc.py` | `C:\00_lym\scratch\sams_ws_sync\` | ✅ 工作站适配版 |
| `verify_run.sh` + 两段 py | `scratch/fc1_stage/` | ✅ 可复用（xTB→G16） |
| `seed_design_v4/`（7 脚本 + 90/158/207 三份种子 + 233 行设计文档 + 3 图） | 项目根 | ✅ 完整、可重跑（~10 s） |
| `janus_diag/`（60+ 诊断脚本） | `tmp/` | ⚠️ 一次性调试碎片，不入库 |
| `janus_poc_20260803/` | `tmp/` | ⚠️ 早期 POC，仅作历史 |
| `fixed_core.py` / `v2` / `core_lib.py` / `build_enum_*.py` / `rank_enum_*.py` / `test_janus_dcb.py` | — | ❌ **tmp 已清，本机无副本**（若需要须从 liu/HPC 取回） |
| 模型权重 `tm_homo_ft_head.pt`（194 MB）/ MACE `samdomain_dipole_ft.model` | `scratch/fc1_stage` / liu | ❌ 不可分发 |
| 文档 | `docs/janus_*.md` + `docs/janus_scheme_versions_20260914/` | ✅ 齐 |
| 结果 CSV（enum/fc 各轮 ranked） | — | ❌ 随 tmp 清理丢失（数字都留在 WORKLOG 与本文件 §4） |

→ **可发布的完整闭环 = L1（filter + 种子设计）+ L3（runner）+ L4（DFT 验证）**；
L2 需要"自带权重"的接口设计（权重不可分发）。

---

## 8. 复现入口

```bash
# 1) 重建 v4 种子集（10 秒，零依赖除 RDKit）
cd seed_design_v4 && python design_seeds_v4.py && python sanitize_v4.py \
    && python anchor_check.py && python fix_final.py

# 2) 验证 filter（零成本，不需模型）
python -c "...fixed_core_v3.make_core_family_filter('seed_design_v4/learn_source_v4.txt')..."
#   期望输出：[cf-filter] learned from 207 mols: 55 substituents, 22 chains
#              seeds: 90 pass: 90

# 3) 发轮（需 TM/MACE 权重 + GPU）
python run_janus_fc_v3.py --out-dir unified_janus_fcv3_output \
    --generations 15 --generation-size 90

# 4) DFT 验证
bash verify_run.sh   # ETKDG → xTB GFN2 → G16 B3LYP/def2-SVP → verify_results.csv
```

---

## 9. 待办

- [ ] fc_v3 核家族轮（BFPCz）是否已出轮 → 未确认，需查 HPC `unified_janus_fcv3_output/`
- [ ] v4 种子（90 条）未跑 TM/MACE 打分 → fitness 分布未知
- [ ] `fixed_core.py/v2` `core_lib.py` `build_enum_*` 从 liu/HPC 取回（否则二期无法复现枚举轮）
- [ ] 合成名单优先级 / 候选 C/F 去留（挂自 09-05，待用户裁决）
- [ ] 靶心口径：用户"homo 5.6"若指 DFT 口径，靶心应设 −5.52 而非 −5.6（FT 口径）
