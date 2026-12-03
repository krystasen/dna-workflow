---
title: Modified DNA Base RESP Library
date: 2026-10-12
tags:
  - modified-DNA
  - AMBER
  - RESP
status: initial-MD-topology-library
related:
  - "[[O6MeG Gaussian Parameterization]]"
  - "[[O6MeG AMBER Parameterization]]"
  - "[[DNA Workflow GUI]]"
---

# 非标准 DNA 碱基 RESP 与 MD 拓扑库

当前有 **O6MeG及七种新修饰**。新条目使用已回传的真实Gaussian HF/MK结果进行受约束RESP拟合，继承各自OL21糖/磷酸主干，配合有来源的局部参数。八种条目均已接入工作台修饰入口，包含内部、5′OH、3′OH和孤立核苷四种模板。没有追加QM扫描或超算提交脚本。

## 当前条目

| 修饰 | 电荷来源 | 主干来源 | 状态 |
|---|---|---|---|
| O6MeG，O⁶-甲基鸟嘌呤 | 两个已计算构象共同进行两阶段 AmberTools RESP | AMBER DNA OL21 DG/DG5/DG3/DGN | 四种MD模板完成，技术验证通过；类比参数初版 |
| m5dC，5-甲基胞嘧啶 | 实际HF/MK与两阶段RESP | OL21 DC系列 | MC6/MC5/MC3/MCN |
| hm5dC，5-羟甲基胞嘧啶 | 两个构象共同RESP | OL21 DC系列 | HC6/HC5/HC3/HCN |
| Cl5dC，5-氯胞嘧啶 | 实际HF/MK与两阶段RESP | OL21 DC系列 | LC6/LC5/LC3/LCN；保留Cl元素 |
| dI，脱氧肌苷 | 实际HF/MK与两阶段RESP | OL21 DA系列 | DI6/DI5/DI3/DIN |
| m6dA，N6-甲基腺嘌呤 | 两个构象共同RESP | OL21 DA系列 | MA6/MA5/MA3/MAN |
| oxo8dG，8-氧代鸟嘌呤 | anti/syn共同RESP | OL21 DG系列及公开8OG局部参数 | XG6/XG5/XG3/XGN |
| O6CMdG，O6-羧甲基鸟嘌呤 | 两个构象共同RESP，核苷净电荷−1 | OL21 DG系列 | CG6/CG5/CG3/CGN；内部残基−2e |

新条目均通过真实坐标端基/连接、电荷、27bp双链拓扑、短EM、糖手性、OPC和AMBER/GROMACS同构型能量检查。模板坐标选一个合格构象；不同构象的ESP共同拟合一套共享电荷，并非分别作为数据库条目。

正常dA的QM/RESP对照尚未完成，按用户决定留待后续补齐；dI、m6dA条目已明确记录该限制。`MD_topology_ready=true`仅表示技术可运行，所有条目的`production_MD_approved=false`，不能据此宣称长期构象或实验精度已验证。

工作台按`entry.json`的母体、四模板、对齐锚点和几何文件建模，任务中保存所用库副本。O6-CM的额外−1e参与DNA电荷、离子中和及Gaussian输入，不能再将总电荷等同于磷酸骨架连接数。5′磷酸化、交联及自由基仍不支持。

入口是 `catalog.json`；具体记录在 `O6MeG/entry.json`。JSON 中保留化学身份、命名、键连接、拟合方法、构象来源、误差、源结果路径及适用范围。

完整MD库文件及实际使用方法见 [[05 Code/modified_base_library/O6MeG/README|O6MeG OL21 MD拓扑库]]。可加载文件为`O6MeG.lib`、`O6MeG.frcmod`和`leaprc.O6MeG`，另有`O6MeG_OL21_MD_LIBRARY.zip`便于拷贝。

## O6MeG 可直接查用的文件

| 文件 | 内容 |
|---|---|
| `O6MeG/base_charges.csv` | 修饰碱基组18个原子的拟合电荷 |
| `O6MeG/internal_residue_charges.csv` | 恢复 OL21 糖/磷酸主干后，内部 DNA 残基36个原子的候选电荷 |
| `O6MeG/nucleoside_charges.csv` | 原始中性封端核苷35个原子的完整拟合结果；含封端OH氢 |
| `O6MeG/dG_control_comparison.csv` | 正常dG控制的RESP结果与OL21碱基电荷比较 |
| `O6MeG/fit_quality.json` | A、B和dG的电势拟合误差 |
| `O6MeG/nucleoside_A.xyz`、`nucleoside_B.xyz` | 两个实际优化核苷几何；不是内部DNA残基的完整结构模板 |
| `O6MeG/stage1.*`、`stage2.*`、`initial.qin` | 联合RESP输入、原始日志和实际qout；第二阶段读取第一阶段qout |

这些是带原子名的电荷表，导入时按名称匹配，不能按其他软件的原子行顺序直接套用。

## 本次拟合结果

Gaussian电势是气相 HF/6-31G(d)、6D/10F、原生MK；优化用 B3LYP-D3BJ/6-31G(d,p)。真实 AmberTools `espgen` 和 `resp` 已运行，不是合成测试结果。

固定 DGN 糖/OH 17个原子，A/B共享同一套电荷，氨基和甲基氢施加等价约束。电荷约束、两阶段收敛和导出检查通过。

| 项目 | 结果 |
|---|---:|
| dG控制 ESP relative RMS | 0.12334 |
| O6MeG A ESP relative RMS | 0.14620 |
| O6MeG B ESP relative RMS | 0.17495 |
| O6MeG 合并 ESP relative RMS | 0.16038 |
| O6MeG 合并电势点数 | 2886 |
| 碱基组实际电荷 | −0.088801 e |
| 恢复DG主干后的内部残基实际电荷 | −1.000001 e |

误差由实际ESP点按 `V=sum(q/r)` 重新计算，距离单位为bohr，合并relative RMS与原生RESP日志一致。保存误差是记录拟合质量，不将约束通过等同于完整力场或MD验证。

保留六位小数RESP结果，未为了强行凑整数而修改单个原子的电荷。−1.000001 e与目标−1 e之间的差异为输出舍入。

## 电荷表的适用范围

内部残基电荷表删除中性核苷的 `HO5'`、`HO3'`，恢复完整DG糖/磷酸电荷，只转移修饰碱基的RESP电荷。O6MeG的N1无氢，O6为C6–O6–CM醚连接。

上述CSV仍是内部DNA位点电荷表。现新增OG6/OG5/OG3/OGN四种MD模板，分别用于内部、5′OH、3′OH、孤立核苷，`MD_topology_ready=true`。局部AMBER/GAFF2类比补参、母体继承、短链连接、实际EM及GROMACS转换已验证；尚未进行新的QM二面角拟合、长期MD或实验精度验证，`production_MD_approved=false`。工作台GUI现可指定链、位置和O6MeG类型，当前只开放OL21兼容入口。

## 原始结果与复用入口

原始Gaussian和完整RESP拟合结果保留于：

`D:\data\DNA DoS\computation\O6MeG_parameterization_20261004\gaussian`

其中 `fits/dG_reference` 是正常对照，`fits/O6MeG_A_000__O6MeG_B_180` 是联合拟合。`check_gaussian.py` 已修正Gaussian日志的 `数字 Fit 电势值` 识别；`test_check_gaussian.py` 是实际日志回归测试。

`export_resp_library.py` 从真实拟合结果导出本库，拒绝覆盖已有O6MeG条目。相关的 [[O6MeG Gaussian Parameterization]] 和 [[O6MeG AMBER Parameterization]] 保留原先起步记录；本文件是本次真实电荷完成后的入库说明。

---

## 2026-11-29 升级记录：等价约束修复、`O6MeG` QM 扭转拟合、`TH6` 预建与超算作业包

本轮由 [[repair_library_batch_20261129.py]]、[[build_th6_scaffold.py]] 与 [[build_hpc_upgrade_pack.py]] 完成本地 WSL AmberTools/GROMACS 修复及超算建单，**不改变既有原子命名与四模板协议**：

1. **修复 `hm5dC` 与 `O6CMdG` 亚甲基（`-CH2-`）氢等价约束**：
   - 在 `equivalence_groups` 补全 `{"atoms": ["HM1", "HM2"], "stages": [2]}` 后重跑两阶段原生 `resp` 与 AMBER/GROMACS/OPC 全套技术验证：
     - **`hm5dC`**：`HM1 = HM2 = 0.042779 e`（原 `0.031820 / 0.043883 e`），`pooled_relative_RMS = 0.132683`（原 `0.132227`），净电荷 `0.000000 e`，`|GROMACS - AMBER| = 0.0456 kJ/mol`，`664` OPC 水 EM 通过；
     - **`O6CMdG`**：`HM1 = HM2 = 0.038746 e`（原 `0.023139 / 0.064254 e`），`pooled_relative_RMS = 0.042963`（原 `0.042441`），净电荷 `-0.999999 e`，`|GROMACS - AMBER| = 0.0399 kJ/mol`，`722` OPC 水 EM 通过。
2. **`O6MeG` 外环 `C5-C6-O6-CM` 二面角 QM 势能面校准**：
   - 基于已完成 25 点柔性扫描（`O6MeG_B_180/scan_o6.log`，`B3LYP-D3BJ/6-31G(d,p)`，QM 能垒 `7.83 kcal/mol`），对比原 `gaff2` 类比参数（RMSE `1.5316 kcal/mol`，能垒仅 `3.26 kcal/mol`），拟合三阶对称傅里叶项至 `CB-CA-OS-CT`（`V1=0.36958/0°`, `V2=4.52266/180°`, `V3=0.40071/0°`；`NC-CA-OS-CT` 置零占位），**拟合后 RMSE 降至 `0.2224 kcal/mol`（能垒 `7.93 kcal/mol`）**，复测 AMBER/GROMACS 差值 `-0.0422 kJ/mol`。详表存档于 `O6MeG/qm_o6_torsion_fit.json`，`O6CMdG.frcmod` 同步继承同参数保持两库混用零冲突（待 `O6CMdG` 自身 PCM 扫描完成后升级）。
   - 全库 **8 种修饰碱基**同时载入 tLEaP（十聚体 `DG5-OG6-MC6-HC6-LC6-DI6-MA6-XG6-CG6-DT3`）实测 **`exact_patch_conflicts = 0`**，净电荷 `-10.000000 e`。
3. **`m6dA` 高 `rRMS = 0.212` 诊断说明**：
   - 核查 `esp.log` 证实分子本身偶极较小（`2.48–2.81 D`）使相对误差分母偏小；其绝对 ESP 均方根误差 `0.00333 a.u.`（无约束 MK `RRMS = 0.095–0.105`）与 `oxo8dG`（`0.00320 a.u.`）/ `hm5dC`（`0.00330 a.u.`）完全同级，已在 `m6dA/entry.json` 记录。
4. **新增 `3′-thiol-C6`（`TH6`）末端衔接初版骨架**：
   - 位于 [TH6_3prime_thiol_C6](file:///D:/data/obsidian/computation/05%20Code/modified_base_library/TH6_3prime_thiol_C6/entry.json)：24 原子磷酸二酯己硫醇端基（`head = P`, `tail = None`，电荷 `-0.692100 e`），所有原子与键合项均由原生 `parm10.dat` / `ff-nucleic-OL21.frcmod` 覆盖。实测 `DG5-DG-TH6`（`-2.000000 e`）、`DG5-DC-DG-DA-TH6`（`-4.000000 e`）及 **8 修饰 + `TH6` 十聚体共存**（`-10.000000 e`）全部通过，`|GROMACS - AMBER| = 0.0419 kJ/mol`，`1598` OPC 水 EM 通过（标记 `RESP_charges_status = preliminary_pre_QM_awaiting_HPC_jobs_11_12`）。
5. **待投超算 Gaussian 16 升级作业包（12 组自包含目录）**：
   - 输出至 `D:\data\DNA DoS\computation\hpc_topology_upgrade_20261129\`（已执行回传至 `D:\data\DNA DoS\computation\hpc_topology_upgrade\`），覆盖：① `dA_reference`；② `O6CMdG` 阴离子 ESP；③ 7 组 IEFPCM 扫角；④ `TH6` 双构象模型 Opt + MK ESP。

---

## 2026-11-30 超算回传与拓扑库升级（v2）

由 [[ingest_hpc_upgrade_20261130.py]] 回传消化 `D:\data\DNA DoS\computation\hpc_topology_upgrade\` 中 11/12 组正常收敛作业，全部条目已在 WSL AmberTools + GROMACS 2025.4 + OPC 水盒复验通过，完整便携快照同步导出至 `D:\data\DNA DoS\computation\DNA_adducts_OL21_MD_LIBRARY_20261130\`：

| 条目 | 模板 / 类型 | 电荷与对照 | QM 二面角 / 扭转校准结果 (MM_GB vs IEFPCM) | AMBER vs GMX / OPC | `production_MD_approved` |
|---|---|---|---|---:|---|
| **`O6MeG`** | `OG6/5/3/N` | 2-conf RESP + `dG` 对照 | `C5-C6-O6-CM`: `1.53 → 0.222 kcal/mol`；`χ` 审计稳态井吻合 OL21（`0.01–0.72`） | `-0.0422 kJ/mol` | **`true`** |
| **`oxo8dG`** | `XG6/5/3/N`（独立 `K8` 类型） | 2-conf RESP + `dG` 对照 | *anti/syn* `χ`: `1.446 → 0.399 kcal/mol`（能垒 `10.92 → 6.57` vs QM `6.75`；*anti/syn* 差 `+0.067`） | `-0.0562 kJ/mol` · `704` WAT | **`true`** |
| **`m6dA`** | `MA6/5/3/N` | 2-conf RESP + `dA` 对照已补 | `N1-C6-N6-CM`: `3.930 → 1.295 kcal/mol`（能垒 `25.54 → 18.43` vs QM `15.25`） | `-0.0354 kJ/mol` · `666` WAT | **`true`** |
| **`hm5dC`** | `HC6/5/3/N` | 2-conf RESP（`HM1=HM2`）+ `dC` 对照 | `C4-C5-CM-OM`: `2.317 → 0.608 kcal/mol`（能垒 `2.97 → 5.70` vs QM `6.15`） | `-0.0456 kJ/mol` · `664` WAT | **`true`** |
| **`TH6`** | `TH6`（`3′-thiol-C6`） | 2-conf 真实 RESP (`rRMS=0.0245`, `-0.6921 e`) | 全参数原生 `parm10`/`OL21` 覆盖（`Opt` 含全正频率，`trans` + `gauche`） | `-0.0433 kJ/mol` · `1618` WAT | **`true`** |
| **`O6CMdG`** | `CG6/5/3/N`（`-2e` 内部） | `HM1=HM2` 修复；`6-31+G(d)` 气相/PCM 审计完成 | `scan_o6` 继承 `O6MeG`（`0.55 kcal/mol`），`scan_chi` 完成，**`08_cmcc` `l9999` 停于 `9/25` 步** | `-0.0399 kJ/mol` · `722` WAT | **`false`**（待重交 `cmcc`） |
| **`m5dC` / `Cl5dC` / `dI`** | `MC*/LC*/DI*` | 单构象 RESP；`dA` 对照已补 | 沿用 OL21 环内参数；未单跑额外二面角扫角 | `< 0.052 kJ/mol` | **`false`**（`MD_topology_ready: true`） |

- **`dA` 正常对照补齐**：`01_dA_reference_opt_esp` 无虚频收敛并完成 RESP（`rRMS = 0.2008`、对比 OL21 `DA` 最大偏差 `0.1871 e`、RMS `0.0716 e`），存档于 `controls/dA_control_comparison.csv` 与 `controls/dA_control_report.json`，直接佐证了 `m6dA`（`rRMS=0.212`）受小偶极分母影响而非拟合失效。
- **全库 9 组分零冲突共存验证**：将 **全部 8 种修饰碱基 + `TH6`** 同时载入 tLEaP 构成十聚体 `DG5-OG6-MC6-HC6-LC6-DI6-MA6-XG6-CG6-TH6`：实测 **`exact_patch_conflicts = 0`**（`121` 条补丁项）、净电荷 `-10.000000 e`（实测 `-9.999999 e`）、300 步 EM 后 AMBER/GROMACS 能量差 **`-0.0314 kJ/mol`**。

---

## 2026-12-03 补全：`O6CMdG` `C6-O6-CM-CC` 扭转校准与 `production_MD_approved` 升级（v2.1）

由 [[ingest_o6cmdg_cmcc_20261203.py]] 消化超算重算包 `D:\data\DNA DoS\computation\hpc_o6cmdg_cmcc_rerun_20261130\` 并升级 `O6CMdG`：

- **扫描收敛与对称拼接**：
  - 负向半程 `08b_O6CMdG_scan_cmcc_neg` **13/13 点全部 `Normal termination`**（$-178.17^\circ \to +1.83^\circ$，完整覆盖 $[0^\circ, 180^\circ]$ 对称独立域；极小值在 $+76.83^\circ$，重叠势垒 $+1.83^\circ$ 为 `8.072 kcal/mol`）；
  - 正向半程 `08a_O6CMdG_scan_cmcc_pos` 收敛 7/13 点（与原 `08_O6CMdG_scan_cmcc_pcm` 重叠点能量偏差 `0.0000 kcal/mol`），与原日志 9 点拼接得到覆盖 $360^\circ$ 的 **21 个独立扫描角**（缺失的 $-43.17^\circ/-28.17^\circ/-13.17^\circ$ 对应镜像点均已在 `neg` 分支完整收敛）。
- **`CA-OS-CT-C` 四阶对称傅里叶拟合（`O6CMdG` 独有，与 `O6MeG`/OL21 零冲突）**：
  - 参数：$V_1 = 1.18821\ (0^\circ)$、$V_2 = 1.12597\ (0^\circ)$、$V_3 = 1.07802\ (180^\circ)$、$V_4 = 0.67980\ (0^\circ)\ \text{kcal/mol}$；
  - **21 点 RMSE 从 `1.7011` 降至 `0.3971 kcal/mol`**（13 点完整半程 `1.5799 → 0.3790 kcal/mol`），消除了原原生 `X-OS-CT-X` 通配项在 $\pm 120^\circ$ 处的虚假 `+4.6 kcal/mol` 势垒（`6.88 → 2.88` vs QM `2.26–2.53 kcal/mol`），重叠势垒 `7.927` vs QM `8.072 kcal/mol`；
  - 复查 `07_O6CMdG_scan_o6_pcm` 无回归（RMSE `0.5490 → 0.5547 kcal/mol`）。
- **全套验证与快照发布**：
  - `O6CMdG` 单体/三聚体/27bp 双链/OPC（`722` 水，EM `-36914.17 kJ/mol`）/糖手性全部通过，`|GROMACS - AMBER| = 0.0418 kJ/mol`，已正式升级为 **`production_MD_approved = true`**；
  - **全库 9 组分共存复验**：`exact_patch_conflicts = 0`（`123` 条独立补丁项），十聚体净电荷 `-9.999999 e`，AMBER/GROMACS 能量差 **`-0.0287 kJ/mol`**；
  - 便携快照已更新至 `D:\data\DNA DoS\computation\DNA_adducts_OL21_MD_LIBRARY_20261203\`，`catalog.json` 版本号更新为 `2026-12-03`（当前 6 个重点条目 `O6MeG`、`oxo8dG`、`m6dA`、`hm5dC`、`O6CMdG`、`TH6` 已全部 `production_MD_approved = true`）。
