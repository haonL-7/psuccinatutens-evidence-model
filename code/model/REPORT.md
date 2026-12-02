# REPORT

产物：model.py、edges.tsv、assumptions.tsv、results/、Figure_model.png（300 dpi）、MODEL_METHODS.md、CHANGES_vs_v1.md。
环境：PYTHONIOENCODING=utf-8、MPLBACKEND=Agg、numpy 2.4.4；单次 model.py 约 20 s，roundtrip_check.py 约 60 s。
本次运行：edges.tsv f892c11f99692bf1… / assumptions.tsv d587372cac1cf6b3… → 结果哈希 e76ce706be1321e9…；种子 20260101；23 条边、38 条观测、6 个设计。

---

## 1 三次往返验证：assumptions.tsv 是输入，不是输出

做法（roundtrip_check.py）：把 assumptions.tsv 里**唯一一个字段** q_transfer 由 0.28 改成 0.38，重跑 model.py；再改回 0.28，重跑；最后用备份覆盖并校验字节一致。中间不对模型做任何改动。

| run | q_transfer | 排序（EIG） | results_hash | 与基线 |
|---|---|---|---|---|
| run1 nominal q=0.28 | 0.28 | D1>D2>D6>D3>D4>D5 | sha256:e76ce706be1321e9440a56dbc3cd1d9a3af6d30c82cbef1c5c4ae23c6ff77dbc | baseline |
| run2 q=0.38 | 0.38 | D1>D2>D6>D3>D4>D5 | sha256:b3d30b6f251b00b2bd5ca00f78afdedba001c1feca7e9d41c6a2440057fc57a1 | changed |
| run3 restored q=0.28 | 0.28 | D1>D2>D6>D3>D4>D5 | sha256:e76ce706be1321e9440a56dbc3cd1d9a3af6d30c82cbef1c5c4ae23c6ff77dbc | identical to baseline |

| 量 | run 1（q=0.28） | run 2（q=0.38） | run 3（q=0.28） | run 3 与 run 1 |
|---|---|---|---|---|
| EIG D1 | 0.090371631 | 0.088606929 | 0.090371631 | 一致 |
| EIG D2 | 0.025520646 | 0.024935082 | 0.025520646 | 一致 |
| EIG D3 | 0.0016148187 | 0.0014584693 | 0.0016148187 | 一致 |
| EIG D4 | 0.0010928645 | 0.0011268465 | 0.0010928645 | 一致 |
| EIG D5 | 0.00036811962 | 0.00035913741 | 0.00036811962 | 一致 |
| EIG D6 | 0.0092714227 | 0.008047479 | 0.0092714227 | 一致 |
| 后验 C1 | 0.042466131 | 0.038367636 | 0.042466131 | 一致 |
| 后验 C2a | 0.41049628 | 0.35818172 | 0.41049628 | 一致 |
| 后验 C2b | 0.020958918 | 0.015332516 | 0.020958918 | 一致 |
| 后验 C3 | 0.0090831091 | 0.0079709643 | 0.0090831091 | 一致 |

结论：

- run 2 与 run 1 的结果**不同**：结果目录哈希由 e76ce706be1321e9… 变成 b3d30b6f251b00b2…；D2 的 EIG 由 0.025520646 降到 0.024935082，C2a 后验由 0.41049628 降到 0.35818172，C2b 由 0.020958918 降到 0.015332516，C1 由 0.042466131 降到 0.038367636。单个字段的改动穿透到了全部输出。
- run 3 与 run 1 **逐字节相同**（同为 e76ce706be1321e9…），且与随后单独运行 model.py 得到的结果哈希一致；assumptions.tsv 恢复后与原始字节一致（restored_byte_identical = true，哈希 d587372cac1c…）。
- 排序在三次运行里都没有变（q 只走符号一致通道，对 EIG 的影响约 2%）。这不构成反例：被验证的命题是「TSV 是参数来源」，而结果哈希与全部数值都改变了。
- 顺带发现并修掉一处真实风险：roundtrip 脚本最初用文本模式写回 TSV，在 Windows 上把换行由 LF 改成 CRLF，于是「改回」后数值相同、字节不同，第三次运行的结果哈希与第一次不相等。改为 newline='' 读写并保留「恢复后字节一致」断言后，往返才真正闭合。若不做这个断言，第 2 条证据就是假的。

## 2 全部自检数值

| 块 | 检查 | 值 | 公差 | 结果 | 说明 |
|---|---|---|---|---|---|
| inputs | edges.tsv rows | 23 | =23 | **PASS** | sha256 f892c11f99692bf1 |
| inputs | assumptions.tsv rows | 152 | >0 | **PASS** | sha256 d587372cac1cf6b3 |
| inputs | q_transfer read from assumptions.tsv | 0.28 | in [0.18,0.38] | **PASS** | no model constant holds this value |
| inputs | prior values read from edges.tsv | 0.8 | matches file | **PASS** | edge E01 |
| double counting | edges whose prior basis overlaps their likelihood | 0 | =0 | **PASS** | the same study never enters prior and likelihood of one edge |
| multilinearity | max repeats of one edge inside a claim | 1 | <=1 | **PASS** | {'C1': 1, 'C2a': 1, 'C2b': 1, 'C3': 1} |
| semantics | P(C2b) > P(C2a) at the nominal register | -0.3895373635 | <=0 | **PASS** | C2b entails C2a by construction |
| semantics | draws violating P(C2b) <= P(C2a) | 0 | =0 | **PASS** | checked in all 1500 random draws |
| EIG validity | configurations checked (normalisation, martingale, KL) | 115172 | >0 | **PASS** | each is one design x claim x configuration |
| EIG validity | max |sum_y P(y) - 1| | 4.440892099e-16 | <=1e-12 | **PASS** |  |
| EIG validity | max |E_y[P(C|y)] - P(C)| | 3.330669074e-16 | <=1e-10 | **PASS** | posterior-mean consistency (martingale) |
| EIG validity | max |EIG - E_y[KL(P_y||P_0)]| | 5.412337245e-16 | <=1e-10 | **PASS** | entropy difference equals expected KL in every configuration |
| EIG validity | failed configurations | 0 | =0 | **PASS** | [] |
| EIG validity | minimum EIG over the nominal register | 0 | >=0 | **PASS** | no floor is applied; a negative value would be reported as a failure |
| EIG validity | clipping/truncation inside design_eig | 0 | =0 | **PASS** | [] |
| EIG validity | max(0) lines that touch a computed information quantity | 0 | =0 | **PASS** | 6 max(0) occurrences in total: the Frechet lower bound, the claim-weight floor, and docstring text; none of them truncates a computed value |
| support | conjunction claims whose independent-caliber value leaves the Frechet bracket | 0 | =0 | **PASS** | max(0, sum p - n + 1) <= P(AND) <= min(p) |
| support | independent-caliber value below the Frechet lower bound | 0 | =0 | **PASS** |  |
| priors | edges clipped at the nominal prior_scale | 0 | =0 | **PASS** | clip range [0.01, 0.99] |
| priors | edges clipped at prior_scale = 1.30 | 0 | reported | **PASS** | clipping is declared, not hidden |
| ledger | tier counts recomputed from the study ledger | F1:{1: 2, 3: 1};F2:{3: 2, 2: 3, 1: 1};F3:{3: 2, 1: 1} | =manuscript | **PASS** | matches the counts stated for Figure 3 |
| register | design parameters outside their own registered range | 0 | =0 | **PASS** | every nominal value sits inside its own registered range |

补注：

- **有效性覆盖不是抽样**：名义配置、2 706 行一次性扫描的每个水平、1 500 次随机抽样、2 个结构变体、23 条边的逐边完美测量，全部进入同一套三项检查，共 115 172 个 (设计, 主张, 配置) 三元组。
- **归一化 4.4e-16 / martingale 3.3e-16 / 熵差=期望 KL 5.4e-16** 都在双精度噪声水平：独立边口径上的主张后验确实是同一联合分布的条件化，因此 EIG 的三条恒等式同时成立。
- **最小 EIG 恰为 0**：出现在设计与主张不相交的情形（D6 对 C1 不触及任何边），不是被截断的负值；代码里没有 max(·,0)，负值会被记为失败并阻止写入结果。
- **被截断的边数 0**：先验最高 0.80，prior_scale = 1.30 时为 0.89，未触及 [0.01, 0.99]；守卫与计数保留，换一批先验时不会静默越界。
- **max(0) 行共 5 处**：Fréchet 下界 max(0, Σp−n+1)、主张权重下限与文档字符串；design_eig 内 0 处。

## 3 不进入结果的量（以及为什么）

| 量 | 旧版状态 | 新版状态 | 理由 |
|---|---|---|---|
| weakest-link 口径的 EIG | 写入 eig_ranking.tsv 并参与排序 | **不计算、不报告** | 以 min 为支撑构不成 martingale；旧实现的 posterior-mean 一致性残差最大 0.1604（概率尺度，非 EIG 偏差） |
| 相关边口径的 EIG | 写入 eig_ranking.tsv 并参与排序 | **不计算、不报告** | 需要 p(θ|y) 的 23 维积分；旧版以重抽平均代替，偏差 0.0304（ρ=0.6）/ 0.0216（ρ=0） |
| min(p) 当作「支持度」 | chain_support.tsv 的 weakest_link_support，并在正文里当概率用（0.789） | **改列为上界**，并附 Fréchet 下界 | 对 AND 事件 min(p) 是上界、完全正相关时可达；当概率用会系统性高估合取主张 |
| 任何 max(·,0) 截断后的 EIG | 使用 | **删除** | 截断使「EIG ≥ 0」检查永真 |

## 4 敏感性扫描的实际规模

| 项 | 数量 |
|---|---|
| 一次性扫描块 | 11（设计 c、设计 f、设计 λ、成本、prior_scale、lambda_mult、q、主张权重、观测 c0、观测 f0、结构） |
| 一次性扫描参数 | 60 |
| 一次性扫描行 | 2 706（60 参数 × 7–8 水平 × 6 设计 + 结构变体） |
| 随机抽样 | 1 500 次，每次同时抽 23 个边先验 + 26 个 (c,f) 对 + 6 个 λ + 6 个成本 + prior_scale + lambda_mult + q |
| 翻转阈值条目 | 40（8 条按 EIG 排序 + 32 条按单位成本排序，各由 48 次二分给出） |
| 设计对 | 15（6 个设计两两） |

## 5 三个必须修的缺陷：逐条对照

| 缺陷 | 修法 | 可核查证据 |
|---|---|---|
| 1 TSV 不是输入 | 两个 TSV 成为唯一参数与结构来源；代码只读、只写 results/；主张表达式也外部化 | results/roundtrip.tsv（改 0.28→0.38 结果变，改回逐字节一致）、selfcheck.tsv 前 4 行 |
| 2 最弱环节/相关边的 EIG 与截断 | 只报独立边口径；三项检查覆盖每个配置；删除全部截断；min(p) 改作上界并附 Fréchet 下界；相关口径撤出 EIG | selfcheck.tsv 第 9–16 行（115 172 个三元组，0 失败）、claim_support.tsv、eig_outcomes.tsv 的 martingale_error / entropy_vs_KL_error 列 |
| 3 稳健性超出扫描范围 | 60 个设计级与全局参数逐项扫、1 500 次全域抽样、40 条翻转阈值；如实报告翻转 | sensitivity_oat.tsv、sensitivity_random_draws.tsv、flip_thresholds.tsv、rank_stability_summary.tsv、review_counterexamples.tsv |

## 6 与旧版数值对照

| 量 | v1 | v2 | 变化原因 |
|---|---|---|---|
| D1 EIG | 0.119 | 0.090372 | 先验重建、E04/E05 收窄、C2b 联合化 |
| D2 EIG | 0.0321 | 0.025521 | 同上 |
| D6 EIG | 0.0122 | 0.009271 | 同上 |
| D3 / D4 / D5 EIG | 0.0060 / 0.0013 / 0.0007 | 0.001615 / 0.001093 / 0.000368 | 同上 |
| 主张 C2a | 0.444 | 0.41050 | 先验重建 |
| 主张 C2b | 0.275（概率口径）/ 0.789（最弱环节，被当作支持度） | 0.020959（联合主张，独立口径） | 语义改为联合 + 最弱环节不再当概率 |
| 主张 C1 | 0.242 | 0.042466 | 先验重建（E04/E05 收窄不改变 C1 的边数；差异来自先验下调与 E06 证据重整） |
| 主张 C3 | 0.055 | 0.009083 | 同上 |
| E23 后验 | 0.362（先验 0.40） | 0.46031（先验 0.50） | 先验不再预含冲突结论 |
| martingale 残差 | 1.1e-16 | 3.3e-16 | 覆盖范围从 24 个组合扩到 115 172 个配置 |
| 前两名稳健性 | 600/600 抽样 | D1 第一 90.7%；D1_λ ≤ 0.586、D2_λ ≤ 0.519 时让位 | 扫描范围纳入设计参数 |

## 7 复现命令

    cd D:/DSH/desktop-temp/model2
    export PYTHONIOENCODING=utf-8
    export MPLBACKEND=Agg
    python model.py            # → results/ 全部表格 + Figure_model.png/.pdf
    python roundtrip_check.py  # → results/roundtrip.tsv、roundtrip.json

model.py 在任一自检失败时打印失败项并以退出码 2 结束；成功时打印排序与通过项数。
