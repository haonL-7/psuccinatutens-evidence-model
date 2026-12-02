# CHANGES_vs_v1

对照对象：D:/DSH/desktop-temp/model/（model.py 1331 行、edges.tsv、assumptions.tsv、Figure_model.png、MODEL_METHODS.md、DRAFT_TEXT.md）。旧目录只读，未作任何修改。

分类：**[重建]** 结构改变；**[修正]** 同一结构下的错误修正；**[推翻]** 旧结论不再成立；**[保留]** 旧结论在新版下依然成立。

---

## 1 [重建] 两个 TSV 变成唯一参数来源（审查缺陷 1）

旧版：EDGES（23 条边，约第 151 行）、OBS（38 条观测，约第 236 行）、DESIGNS（6 个设计，约第 496 行）、LAM_HOST/LAM_STRAIN/LAM_DESIGN、Q_TRANSFER=0.28、S_PERT=0.12、claim 表达式与权重全部是 Python 常量；edges.tsv 与 assumptions.tsv 只被 wtsv() **写出**，从不读入。改 TSV 后重跑一定被常量覆盖。

新版：

- edges.tsv 承载边结构、命题类型、scope、直接性、**先验与先验区间**、**先验已概括的研究**、**映射观测**（study/sign/design/domain）。
- assumptions.tsv 承载 152 行参数：检出通道表、λ 三张表及其区间、研究台账、6 个设计的全部目标边与 (c,f,λ,成本) 及其区间、主张权重与**主张表达式文本**、q、先验缩放与截断、蒙特卡洛设置、检验用常量。
- model.py 只读不算常量：后验/BF/EIG 写进 results/，不再回写输入文件（旧版会把 posterior 写回 edges.tsv，同时又把边表当常量读）。
- 主张表达式也被外部化：claim_expr[C1] = "E01 & E02 & ... & E09"，由 model.py 用一个小型解析器解析 &、|、括号。改结构 = 改 TSV。

**往返验证（results/roundtrip.tsv、roundtrip.json）**：q_transfer 0.28 → 0.38 → 0.28。run 2 的 results_hash 与 run 1 不同（D2 EIG 0.025521→0.024935，C2a 后验 0.410496→0.358177），run 3 与 run 1 **逐字节相同**（f5f9812692d2e31c…），assumptions.tsv 恢复后哈希一致。详见 REPORT.md 第 1 节。

## 2 [修正/重建] 最弱环节与相关边口径的 EIG 不成立（审查缺陷 2）

旧版 design_eig 先用独立边口径算主张分布，再对被测边取 min（weakest-link 口径）或重抽一次高斯扰动（corr 口径）；两者都不是在同一个联合分布上条件化，因此 martingale 不成立。旧版仍把它们写进 eig_ranking.tsv 的 EIGweak_* 列并参与排序，同时用 max(H0−H1, 0.0) 把负值截零，使「EIG 非负」检查永远通过。

新版：

1. **只报独立边口径的 EIG**。该口径下 C 对边多重线性（自检：每条边在一条主张里最多出现一次），martingale 精确成立。每一个报告过的 EIG 都要同时通过归一化、martingale、熵差=期望 KL 三项检查（公差 1e-12 / 1e-10 / 1e-10），覆盖 115 172 个配置三元组，实测最大偏差 4.4e-16 / 3.3e-16 / 5.4e-16，0 失败。
2. **删除所有 max(·,0) 截断**。design_eig 内 max(/maximum( 出现 0 次；负 EIG 记为失败而不是被抹平。
3. **最弱环节改作「支持度上界」**：对 AND 事件有 max(0, Σp−n+1) ≤ P(全部成立) ≤ min(p)，min 是上界、完全正相关时可达。claim_support.tsv 现在同时给下界、上界、独立值、混合值，并有 min_edge_is_an_upper_bound = TRUE 一列，**不参与任何 EIG 与排序**。
4. **相关边口径从 EIG 与排序论证中撤出**（选的是审查给的第二条路径），只作支持度敏感性。理由见 MODEL_METHODS.md 第 6 节：混合模型本身合法（混合值全部落在 Fréchet 区间内），但要在其上算 EIG 必须对 23 维潜变量在给定产出后积分；旧版的重抽平均是 E[∏θ_e] 而不是 P(C|y)，这正是审查测到的 0.0304 / 0.0216 偏差的来源。

审查实测偏差（最弱环节 0.1604、相关 ρ=0.6 0.0304、扰动 ρ=0 0.0216、独立边 5.6e-17）在新版里对应三个动作：最弱环节不再进入 EIG（偏差概念不适用），相关口径不再进入 EIG（偏差概念不适用），独立边口径保留并给出 3.3e-16 的 martingale 残差。

## 3 [修正] 稳健性结论超出实际扫描范围（审查缺陷 3）

旧版扫描：600 次抽样只动三个全局量（prior_scale、宿主/菌株折扣指数、q），却在 DRAFT_TEXT 里写成「The top two places hold under every level of prior strength, cross-host discount, study dependence, both structural variants and both discordance rates, and in 600 of 600 parameter draws」。候选设计自己的 c、f、λ、成本完全没被扫过。

新版：11 个块、60 个参数、2 706 行一次性扫描（每个设计的每条目标边的 c 与 f、每个设计的 λ 与成本、两个观测类别的 c0/f0、prior_scale、lambda_mult、q、主张权重、两个结构变体），外加 1 500 次全域随机抽样（同时抽 23 个边先验各自区间、6 个设计的 λ/成本/26 个 (c,f) 对、prior_scale、lambda_mult、q）。翻转阈值用 48 次二分逼近，且分别给「按 EIG」与「按单位成本」两套。

**结论被推翻（第 4 节表格给出逐条对照）**：D1 在 D1_λ ≤ 0.586 时让出第一（登记区间下界 0.5，所以区间内确实会输），D2 在 D2_λ ≤ 0.519 时被 D6 反超；随机抽样中 D1 第一的比例是 90.7%、D2 第二的比例是同量级，完整名义排序只复现 9.1%。审查给的两个反例都被复现（results/review_counterexamples.tsv）。

**没有收窄任何区间**：λ 仍沿用旧登记的 [0.5, 1]（D5 例外，见第 5 节），所以两个反例仍在扫描范围内。

## 4 [修正] 登记表内部矛盾（审查缺陷 3 第 3 点）

| 条目 | 旧版 | 新版 | 处理 |
|---|---|---|---|
| 成本区间 | 6 个设计统一 20–120 | D1 30–120 / D2 12.5–50 / D3 6–24 / D4 4–16 / D5 1.5–6 / D6 0.5–2 | 区间必须包含自己的基线；按基线 ×[0.5, 2] 登记并在 source_detail 写明理由 |
| D5_lambda | 0.30，区间 0.5–1 | 0.30，区间 0.15–0.45 | 基线在区间外；改区间不改基线，理由写进 assumptions.tsv |
| lambda_host[REVIEW] | 0.05，区间 0.1–1 | 0.05，区间 0.025–0.075 | 同上；λ 表统一名义 ±50% 截到 [0,1] |
| prior_scale | 抽到 1.3，高先验会超过 1（旧最高先验 0.97 → 1.111） | 统一截断到 [0.01, 0.99]，并把被截断边数写进自检 | 名义 0 条；新版最高先验 0.80，s=1.30 时为 0.89 |
| structure_C1 | 登记 parallel，代码算 series | 登记 series（与代码一致） | 析取形式作为 claim_expr_alt[C1] 敏感性水平 |

新增自检「任何名义值必须落在自己登记的区间内」，本次违反数 0。

## 5 [重建] C2a / C2b 的语义（审查另需处理 4）

旧版：C2a = E03 & E18；C2b = E03 & E04 & E05 & E06 & E11 & E12 & E15 & E13 & E14 & E16（**不含 E18**）。于是「中介成立但给药无效」是一个有正概率的并列成功状态（旧版数值下约占 0.29 的互补空间），C2b 不蕴含 C2a。

新版选**联合主张**：C2b = E03 & E18 & （中介链）。蕴含关系变成结构性的，不依赖假设；自检断言 P(C2b) ≤ P(C2a) 在名义配置与 1 500 次抽样中成立（0 违反）。条件读法仍然报告，但只作描述：P(C2a) = 0.4105、P(mediation) = 0.0511、P(C2b) = 0.0210、P(mediation|administration) = 0.0511。

为什么不用条件形式做主张：独立边口径下条件化不改变任何数值（边集不相交），唯一被改变的是两个主张之间的关系，而那不该由数据决定；用条件形式报告「0.0511」还会被读成「中介大概率成立」，与联合主张的 0.0210 相差 2.4 倍。

## 6 [重建] 先验与似然重复计入（审查另需处理 5）

旧版：先验的 source_detail 直接引用随后又进入 OBS 的同一批研究。E23 最露骨：prior 0.4 的说明是「Lan 2025 (+); Hu 2024 (−)」，随后 Lan(+) 与 Hu(−) 的 BF 又各乘一遍。同类情况出现在 E13/E14/E19–E22（Lan 2025 既写进先验又进似然）等。

新版规则：一条命题上同一研究只能进一次。prior_basis_studies 显式列出「已概括进先验的研究键」，代码检查它与该边似然研究集合的交集为空（23 条边全部为空，evidence_ledger.tsv 的 double_counting_check 列全 PASS）。因此**全部 23 个先验值按背景/机制证据重建**，取值规则写进每一行的 prior_basis_note。同一研究支持多条边的依赖被声明（study_shared_with_other_edges 列）而不是被禁用。

后果：E23 先验 0.40 → 0.50，观测把它压到 0.460（旧版 0.362）；四个主张的后验整体改变（第 7 节）。

## 7 [修正] D2 的 EIG 分解（审查另需处理 6）

结果写进 results/eig_by_claim_share.tsv。旧版约 84.6% 来自 C2a，新版是 92.5%（C2a 0.1416 bits，C2b 0.0098，C3 0.00086，C1 恰为 0，因为它不触及 C1 的任何边）。这不是程序缺陷：D2 的目标边含 E18，而 E18 是 C2a 的两条边之一，所以 D2 的信息几乎全部来自「顺手测屏障终点」；只有 D2 能做的必要性检验（E11/E12/E13）贡献 6.4%。D1 也同理（90.2% 来自 C2a），去掉 C2a 后 D1 掉到第二（leave_one_claim_out.tsv）。

## 8 [重建] Edge 定义收窄（审查另需处理 7）

| 边 | 旧版表述 | 新版表述 | 理由 |
|---|---|---|---|
| E04 | expresses (scp cluster present **and functional**) | carries the scp cluster: **sequence present only** | Table S2 是 reciprocal BLASTp/tblastn，只证明序列存在与同一性 |
| E05 | generalises to (conservation in the porcine isolate) | carries an orthologous cluster: **sequence present only, activity not established** | 没有对猪源分离株的酶活测量 |
| E06 | catalyses (succinate -> propionate) | **is an active** succinate -> propionate **pathway** | 功能活性归到这里，证据为纯培养生化（WAT）与体内丙酸升高（LAN） |
| D1 目标边 | E03, **E05**, E06, E18, E23 | E03, **E06**, E18, E23 | 表型测量不能更新纯序列命题；D6（序列比对）才是 E05 的测量 |

新增 proposition_type 列（sequence / activity / association / mechanism / translation / process），把「哪类证据能动能边」写成数据而不是注释。

## 9 结论逐条对照

| # | 旧版结论 | 新版 | 因为 |
|---|---|---|---|
| 1 | EIG 排序 D1 > D2 > D6 > D3 > D4 > D5；数值 0.119 / 0.0321 / 0.0122 / 0.0060 / 0.0013 / 0.0007 | **[保留]** 同一排序；数值 0.090372 / 0.025521 / 0.009271 / 0.001615 / 0.001093 / 0.000368 | 排序方向不变；数值变化来自先验重建、E04/E05 收窄、C2b 联合化 |
| 2 | 按单位成本 D6 第一、D1 第三 | **[保留]** | 同上 |
| 3 | 「前两名在全部声明范围内稳健，600/600 抽样不变」 | **[推翻]** | 扫描范围根本没包含候选设计的 c/f/λ/成本；纳入后 D1 在 D1_λ ≤ 0.586、D2 在 D2_λ ≤ 0.519 时让位，随机抽样中第一名的复现率是 90.7% |
| 4 | 「交换只发生在第 3–5 名，prior_scale = 0.057 / 0.407 / 1.223 / 1.358」 | **[推翻]** | 计入设计自身参数后，D3>D4 在 85.9% 的抽样里互换（均值上 D4 在前），而 D1/D2 与 D3/D4/D5 之间的稳定关系才是真正的「不变」部分 |
| 5 | 「四个主张里 mediation 支持度最高，0.789」 | **[推翻]** | 0.789 是 min(p) 上界，不是概率；真正可采纳的概率是 0.0210（独立）/0.0315（混合），mediation 是支持度最低的主张之一 |
| 6 | 两个传播口径「不可互换，都报告」 | **[推翻]**（口径保留其一） | 只有独立边口径满足 martingale，于是只有它能承载 EIG；最弱环节退化为上界，相关口径退化为支持度敏感性 |
| 7 | martingale 残差 1.1e-16 | **[修正]** | 该残差只可能来自独立边口径；新版在 115 172 个配置上给出 3.3e-16，并逐个配置报告 |
| 8 | D1 的 EIG 中 70% 来自给药主张 | **[修正]** | 新版 90.2%（D2 为 92.5%）；比例升高是因为 C2b 变成联合主张后信息更少 |
| 9 | D1 在成本低于 9.8 单位时成为成本有效选择 | **[修正]** | 数值重算为 9.75，但该值落在 D1 自己登记的 [30, 120] 之外，等于一个不可达条件；新版明确指出 |
| 10 | E23：聚合 BF 0.853、后验 0.362；q 在 [0.02, 0.50] 内抬不到先验之上 | **[修正]** | 先验重建为 0.50（不再预含冲突），后验 0.460，BF 仍 0.853；q 扫描（登记区间 [0.18, 0.38]）后验 0.432–0.481，仍低于先验 |
| 11 | 把相反结果当同向结果会得到 BF 1.465、后验 0.494 | **[修正]** | 新版 BF 1.465 不变（同一 (c,f)），后验 0.594（先验 0.50） |
| 12 | 主张后验：给药 0.444、中介 0.275、致病抑制 0.242、脂沉积 0.055 | **[推翻]** | 数值全部改变：C2a 0.410、C2b 0.021、C1 0.042、C3 0.0091；中介的旧值 0.275 是独立口径下的连乘，但它与最弱环节的 0.789 并列陈述，构成了「中介最好、也最差」的自相矛盾陈述 |
| 13 | 干预设计 D2 的价值来自「只有它能测必要性」 | **[修正]** | 6.4% 的价值来自必要性检验，92.5% 来自与 D1 共享的屏障终点；这条论证需要重写 |
| 14 | 「不给层级权重、层级不变成似然比」 | **[保留]** | 机制未变，且新增 λ 区间扫描证明结论不依赖具体 λ |
| 15 | 13 项研究的层级计数与 Figure 3 一致 | **[保留]** | 自检仍复现 F1{1:2,3:1}、F2{1:1,2:3,3:2}、F3{1:1,3:2} |

## 10 未改变的部分

- 23 条边的拓扑与 ID、38 条观测的归属、6 个候选设计的定义与 (c,f) 基线。
- 检出模型 + 转移系数的机制（c_eff = 0.5 + λ(c−0.5)），以及「相反结果产生 BF < 1」的处理。
- 13 项研究的台账与层级计数；Figure 3 的计数规则。
- 结果「不是功效、不是效应量、不是 meta-analysis」的定位，以及「声明值 + 登记区间」的做法。

## 11 文件对照

| 旧 | 新 | 说明 |
|---|---|---|
| model.py（常量 + 写 TSV） | model.py（读 TSV + 写 results/） | 同一文件名，职责相反 |
| edges.tsv（含 posterior 列，被写出） | edges.tsv（纯输入，无 posterior） | 后验移到 results/edge_posteriors.tsv |
| assumptions.tsv（112 行，写完即弃） | assumptions.tsv（152 行，读入） | 新增设计目标边、主张表达式、结构变体、区间理由 |
| results/eig_ranking.tsv（含 weakest 列） | results/eig_ranking.tsv（仅独立口径） | 另加 eig_by_claim_share.tsv |
| results/robustness_scan.tsv（19 个水平） | results/sensitivity_oat.tsv（2 706 行）+ sensitivity_random_draws.tsv（1 500 行）+ flip_thresholds.tsv（40 行）+ rank_stability_summary.tsv | 扫描范围扩到设计参数 |
| — | results/evidence_ledger.tsv、claim_semantics.tsv、review_counterexamples.tsv、conflict_counterfactual.tsv、e23_q_sweep.tsv、roundtrip.tsv | 新增 |
| Figure_model.png（面板 C 标题写 four） | Figure_model.png（标题写实际块数与水平数：5 blocks / 20 levels） | 面板 C 改为「全局块 + 每个设计最不利水平」 |
