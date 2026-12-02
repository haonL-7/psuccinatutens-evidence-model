# 检索与筛选日志 · Phascolarctobacterium succinatutens 证据映射复跑

检索日 **2026-12-01** ｜ 数据源 Europe PMC REST（含 MEDLINE/PubMed 索引）｜ 判定单位：单条记录

本文件与 screening_decisions.tsv、included_table.tsv、new_since_20250515.md 构成一套完整可复现材料。

## 1. 一句话结论

去重后 380 条全部完成逐条判定：**纳入 15 条、背景 25 条、排除 340 条**（其中 325 条菌名从未出现在标题或摘要中）。纳入的 15 条里只有 4 条属于稿件 Table S1.1–S1.3；2025-05-15 之后发表且符合纳入标准的只有 2 条，其中 1 条（Lan 2025）稿件已收录，真正的净新增是 **1 条**（Haller 2026，F2 肠屏障），**不改变任何功能的最高层级**。

## 2. 检索式与命中数

| 检索式 | 域 | 命中数（2026-12-01） | 实际取回 |
|---|---|---|---|
| A | 猪宿主 | 100 | 100 |
| B | 琥珀酸/丙酸/SCFA | 311 | 311 |
| C | 屏障/紧密连接/通透性 | 263 | 263 |
| D | 脂质/肥胖/脂肪 | 296 | 296 |
| **合计** | — | **970** | **970** |

检索式为：("Phascolarctobacterium succinatutens" OR "P. succinatutens") AND (域词表)，逐式结果见 work/raw_[ABCD].json（原始 API 返回，可离线复核）。

**与上级记录的一致性**：A=100、B=311、D=296 三条完全一致；C 式本轮返回 **263**，上级记录为 264，差 1 条。Europe PMC 的 hitCount 随索引更新而变动，本日志一律以本轮实际返回值记录，未做任何手工调整。

## 3. 去重

- 四条检索式合计命中 **970** 条；
- 按 DOI → PMID → (source,id) 优先级去重，得到唯一记录 **380** 条，即剔除重复 **590** 次（317 条被 ≥2 条检索式同时命中）；
- 标题中含菌名（succinatutens 或 Phascolarctobacterium）的记录 **11** 条，与上级给出的 11 条一致。

## 4. 四阶段计数（可直接写入 Methods / PRISMA-ScR）

| 阶段 | 计数 | 依据 |
|---|---|---|
| Records identified（4 个检索式合计） | 970 | §2 |
| Duplicates removed | 590 | §3 |
| **Records screened（去重后 identified）** | **380** | §3 |
| Records excluded at title/abstract screening | 325 | 菌名未出现于标题/摘要（E1，见 §5、§10） |
| **Assessed for eligibility（逐条读摘要判定）** | **55** | 标题或摘要中出现菌名 |
| — 其中保留为背景（不进入定性综合） | 25 | §6 |
| — 其中排除（off-topic，与本主题无关） | 15 | §6 |
| **Studies included in qualitative synthesis** | **15** | included_table.tsv |
| 附：建议下一轮全文核验 | 64 | 见 §10（不计入任何阶段的纳入数） |

> PRISMA 说明：本轮的 assessed for eligibility 是**摘要级**合格性评估（55 条），未做全文评估。若稿件要写 full-text assessed，须先完成 §10 的 64 条全文核验，该数字届时会变化。

## 5. 判定规则（先声明，后执行）

**纳入（include）**：报告 P. succinatutens 或 Phascolarctobacterium 属，且满足下列之一——(a) 对该菌/属本身的功能测定（琥珀酸利用、丙酸生成、屏障/通透性、脂质或体重终点）；(b) 摘要中显式建立该菌/属与 F1–F3 终点的关联（相关统计或同向共报的功能终点）；(c) 可提取的种级丰度–表型关联（对应稿件 Level 1 口径）。

**背景（background）**：菌名出现在标题/摘要，但只作为菌群组成或丰度差异被列出，或功能终点超出 F1–F3 三项预设主张（如抗氧化），无 F1–F3 可提取终点。保留在映射中，不计入定性综合。

**排除（exclude）**：E1 = 菌名未出现在标题或摘要（Europe PMC 全文词匹配命中），摘要级无法提取菌/属级数据；off-topic = 菌名出现在摘要，但研究主题与三项功能主张无关（肿瘤、神经、免疫、骨、心血管等）。

**仅按标题判定**：5 条无摘要记录（§8），一律标注「摘要不可得，按标题判定」。

**uncertain**：本轮 0 条。55 条摘要级记录均可依据摘要明确定判；325 条 E1 记录的排除理由统一为「菌名不在标题/摘要」，属可机械核验的事实而非内容判断，因此不产生 uncertain。若下一轮做全文核验，§10 的 64 条才是可能产生 uncertain 的位置。

## 6. 判定分布

| 判定 | 条数 | 说明 |
|---|---|---|
| include | 15 | 见 included_table.tsv |
| background | 25 | 属/种级丰度报告，无 F1–F3 终点 |
| exclude（E1：菌名不在标题/摘要） | 325 | 其中 64 条标题落在 F1–F3 域，标 fulltext_flag |
| exclude（off-topic） | 15 | 见 screening_decisions.tsv 的 reason 列 |
| **合计** | **380** | |

## 7. 与稿件现有 15 篇的交叉核对（本轮最关键的结果）

Table S1.1–S1.3 中可点名的 12 个不同研究（Figure 3 图注亦写 Twelve distinct studies）逐一核对如下：

| 研究 | DOI | 是否在本轮 380 条内 | rec_no | 标题/摘要/关键词是否含菌名 |
|---|---|---|---|---|
| Watanabe 2012 | 10.1128/aem.06035-11 | 是（rec 001） | 001 | 含（种名） |
| Hu 2024 | 10.1093/ismejo/wrad037 | 是（rec 201） | 201 | 含（种名） |
| Lan 2025 | 10.1038/s41522-025-00792-w | 是（rec 288） | 288 | 含（种名） |
| Nagao-Kitamoto 2020 | 10.1038/s41591-020-0764-0 | 是（rec 044） | 044 | 含（属名） |
| Zhou 2022 | 10.1080/19490976.2022.2091369 | **否** | — | 不含 |
| Wang 2025 | 10.1093/ismejo/wraf069 | **否** | — | 不含 |
| Spiga 2017 | 10.1016/j.chom.2017.07.018 | **否** | — | 不含 |
| Coyte & Rakoff-Nahoum 2019 | 10.1016/j.cub.2019.04.017 | **否** | — | 不含（综述） |
| Xiao 2021 | 10.1128/mSystems.01374-20 | **否** | — | 不含 |
| Andrani 2024 | 10.1016/j.rvsc.2024.105231 | **否** | — | 不含 |
| Tong 2016 | 10.3389/fphar.2016.00253 | **否** | — | 不含 |
| Li 2025 | 10.3390/vetsci12020102 | **否** | — | 不含 |
| Li 2022（正文参考文献[3]，未入 S1 表） | 10.1039/d2fo01958b | **否** | — | 不含 |

**结论（三条，均可复核）**

1. 12 篇中只有 **4 篇**（Watanabe 2012、Hu 2024、Nagao-Kitamoto 2020、Lan 2025）能被这四条种名限定检索式检索到。

2. 其余 9 篇（含正文参考文献中的 Li 2022）在 Europe PMC 中**都存在**，但用 DOI 逐条回查其标题、摘要、关键词，**均不含 Phascolarctobacterium 或 succinatutens**。也就是说：它们不可能被任何菌名限定检索式（种名或属名）命中，属于人工补入的通路/背景文献（丙酸、SCFA、屏障、脂质通路、竞争互作类论文）。

3. 因此稿件 Methods 里「166 条 → 100 条筛读 → 40 篇全文 → 15 篇纳入」的链条，与本轮 380 条的实际交集只有 4 篇。若要把 PRISMA 写实，必须把「检索获得（search-identified）」与「人工补入的背景/通路文献（hand-selected context）」分成两条来源列，否则 included n=15 会被审稿人质疑为不可复现。另需注意：稿件正文写 15 篇，而 Table S1.1–S1.3 实际只有 12 个不同研究、Figure 3 图注也写 12，这处内部不一致同样需要统一。

> 补充核验：把菌名放宽到属名后，四条检索式的命中数分别升至 A=1265、B=4096、C=3827、D=4558（仅取首页 1000 条做成员回查，未做全量分页）。属名放宽不会带回上述 9 篇，因为它们连属名都不含。

## 8. 摘要不可得的记录（按标题判定，单列）

| rec_no | 年份 | DOI | 标题 | 判定 |
|---|---|---|---|---|
| 020 | 2018 | — | UEG Week 2018 Poster Presentations | exclude（摘要不可得，按标题判定） |
| 134 | 2023 | — | 253 Understanding the Health Benefits of Feeding Treated Wheat Straw for Weanl | exclude（摘要不可得，按标题判定） |
| 135 | 2023 | — | 254 Intestinal Oxidative Damages By F18+Escherichia Coli and Its Amelioration  | exclude（摘要不可得，按标题判定） |
| 136 | 2023 | — | A Network Pharmacology and Molecular-Docking-Based Approach to Identify the Pr | exclude（摘要不可得，按标题判定） |
| 205 | 2024 | 10.3389/fcimb.2024.1413473 | Editorial: The interplay of gut-microbiome between infection and inflammation. | exclude（摘要不可得，按标题判定） |

这 5 条的标题均未出现菌名，按 E1 排除。其中 rec 135 与 rec 170（Duarte 2023, Antioxidants）是同一研究的会议摘要版与期刊版，属两条独立记录，去重按 DOI/ID 保留为两条。

## 9. 非英文记录

**0 条**。380 条中 377 条 language=eng，另 3 条无语言字段但题录为英文。因此本轮「非英文且无可提取数据」类别为空，无需单列条目。

## 10. 建议下一轮全文核验的 64 条（E1-flagged）

这 64 条的标题落在 F1–F3 语义域（琥珀酸/丙酸/SCFA/屏障/脂肪），但因标题与摘要都没出现菌名而被 E1 排除。它们**不计入本轮任何阶段计数**，仅作为下一轮全文核验的待办清单。

| rec_no | 年份 | 标题 |
|---|---|---|
| 005 | 2014 | Phylogenetic distribution of three pathways for propionate production within the human gut m |
| 007 | 2016 | The Common Gut Microbe Eubacterium hallii also Contributes to Intestinal Propionate Formatio |
| 009 | 2017 | Are Short Chain Fatty Acids in Gut Microbiota Defensive Players for Inflammation and Atheros |
| 014 | 2018 | Gut Microbiota, Short-Chain Fatty Acids, and Herbal Medicines. |
| 019 | 2018 | The Role of Succinate in the Regulation of Intestinal Inflammation. |
| 026 | 2019 | Faecal bacterial and short-chain fatty acids signature in hypercholesterolemia. |
| 028 | 2019 | Gut microbiome meta-analysis reveals dysbiosis is independent of body mass index in predicti |
| 029 | 2019 | Gut microbiota-derived succinate: Friend or foe in human metabolic diseases? |
| 034 | 2019 | Secondary Bile Acids and Short Chain Fatty Acids in the Colon: A Focus on Colonic Microbiome |
| 042 | 2020 | Gut microbiota modulation with long-chain corn bran arabinoxylan in adults with overweight a |
| 048 | 2020 | Oral Supplements of Combined Bacillus licheniformis Zhengchangsheng® and Xylooligosaccharide |
| 054 | 2020 | The Effect of Probiotics on the Production of Short-Chain Fatty Acids by Human Intestinal Mi |
| 056 | 2020 | The protective role of short-chain fatty acids acting as signal molecules in chemotherapy- o |
| 058 | 2021 | A Comprehensive Analysis of the Colonic Flora Diversity, Short Chain Fatty Acid Metabolism,  |
| 080 | 2021 | Modulation of Adipocyte Metabolism by Microbial Short-Chain Fatty Acids. |
| 081 | 2021 | Modulation of Short-Chain Fatty Acids as Potential Therapy Method for Type 2 Diabetes Mellit |
| 097 | 2022 | Divulging a Pleiotropic Role of Succinate Receptor SUCNR1 in Renal Cell Carcinoma Microenvir |
| 103 | 2022 | Gut microbiota-derived short chain fatty acids are potential mediators in gut inflammation. |
| 112 | 2022 | Microbiota-derived short-chain fatty acids: Implications for cardiovascular and metabolic di |
| 116 | 2022 | Orally administered Odoribacter laneus improves glucose control and inflammatory profile in  |
| 117 | 2022 | Potential of gut-derived short-chain fatty acids to control enteric pathogens. |
| 121 | 2022 | Rhubarb Enema Increasing Short-Chain Fatty Acids that Improves the Intestinal Barrier Disrup |
| 124 | 2022 | Role of Short Chain Fatty Acids in Epilepsy and Potential Benefits of Probiotics and Prebiot |
| 125 | 2022 | Short-Chain Fatty Acids in Chronic Kidney Disease: Focus on Inflammation and Oxidative Stres |
| 130 | 2022 | The Role of Gut Microbiota and Metabolites in Obesity-Associated Chronic Gastrointestinal Di |
| 131 | 2022 | The Urinary Microbiome; Axis Crosstalk and Short-Chain Fatty Acid. |
| 136 | 2023 | A Network Pharmacology and Molecular-Docking-Based Approach to Identify the Probable Targets |
| 138 | 2023 | Age Rather Than Supplementation with Oat β-Glucan Influences Development of the Intestinal M |
| 149 | 2023 | Contribution of the microbiome for better phenotyping of people living with obesity. |
| 157 | 2023 | Extracellular succinate induces spatially organized biofilm formation in Clostridioides diff |
| 164 | 2023 | Gut microbiota-derived short-chain fatty acids regulate gastrointestinal tumor immunity: a n |
| 168 | 2023 | Implication of gut microbes and its metabolites in colorectal cancer. |
| 179 | 2023 | Pleiotropic activities of succinate: The interplay between gut microbiota and cardiovascular |
| 181 | 2023 | Regulation of short-chain fatty acids in the immune system. |
| 183 | 2023 | Short-Chain Fatty Acids-A Product of the Microbiome and Its Participation in Two-Way Communi |
| 184 | 2023 | Short-Chain Fatty-Acid-Producing Bacteria: Key Components of the Human Gut Microbiota. |
| 185 | 2023 | Short-chain fatty acids in diseases. |
| 187 | 2023 | Succinate metabolism and its regulation of host-microbe interactions. |
| 192 | 2023 | β-mannanase supplementation in diets reduced in 85 kcal metabolizable energy/kg containing x |
| 194 | 2024 | 16S rRNA and metabolomics reveal the key microbes and key metabolites that regulate diarrhea |
| 223 | 2024 | High fat diet is associated with gut microbiota dysbiosis and decreased gut microbial derive |
| 226 | 2024 | Insights into the interplay between gut microbiota and lipid metabolism in the obesity manag |
| 229 | 2024 | Metagenomic sequencing identified microbial species in the rumen and cecum microbiome respon |
| 236 | 2024 | Short-Chain Fatty Acid (SCFA) as a Connecting Link between Microbiota and Gut-Lung Axis-A Po |
| 247 | 2024 | The interplay between gut microbiota, short-chain fatty acids, and implications for host hea |
| 250 | 2024 | Unlocking gut-liver-brain axis communication metabolites: energy metabolism, immunity and ba |
| 272 | 2025 | Exploring the mediating role of the plasma lipidome in the pathway from the gut microbiota t |
| 281 | 2025 | Gut Microbiota: An Important Participant in Childhood Obesity. |
| 283 | 2025 | Gut commensals-derived succinate impels colonic inflammation in ulcerative colitis. |
| 293 | 2025 | Improvement of the inflammation-damaged intestinal barrier and modulation of the gut microbi |
| 300 | 2025 | Methanogenesis associated with altered microbial production of short-chain fatty acids and h |
| 301 | 2025 | Microbiota and short chain fatty acid relationships underlie clinical heterogeneity and iden |
| 306 | 2025 | Rethinking Short-Chain Fatty Acids: A Closer Look at Propionate in Inflammation, Metabolism, |
| 310 | 2025 | Structural and functional characterization of gut microbiota in dyslipidemic patients from h |
| 313 | 2025 | The impact of gut microbial short-chain fatty acids on colorectal cancer development and pre |
| 325 | 2026 | Beneficial Roles of Bioconversion-Derived Metabolites of Dietary Components as Potential Bio |
| 336 | 2026 | Engineered microbes to enable a circular economy for biodegradable plastics. |
| 344 | 2026 | Gut Microbiota-Derived Short-Chain Fatty Acids in Inflammatory Bowel Disease: Mechanistic In |
| 351 | 2026 | Increasing gut short-chain fatty acids protects intestinal barrier function but does not spa |
| 353 | 2026 | Integrative hologenomic analysis reveals apolipoprotein D-associated host-microbe metabolic  |
| 360 | 2026 | Microbiota-derived short-chain fatty acids in hematopoietic stem cell transplantation: immun |
| 362 | 2026 | Multi-omics analysis reveals maternal gut microbiota-derived short-chain fatty acids and pro |
| 371 | 2026 | Short-Chain Fatty Acids as Modulators of the Gut-Immune Axis in Inflammatory Bowel Disease:  |
| 372 | 2026 | Succinate-driven virulence enhancement in hypervirulent &lt;i&gt;Klebsiella pneumoniae&lt;/i |

## 11. 边界判定（near-miss）说明

- **属级而非种级也被纳入的 3 条**：Ogata 2019（P. faecium 全基因组）、Shigeno 2019（P. wakonense 新种）、Ikeyama 2020（P. faecium 共培养）。依据是上级给定的纳入口径明确允许「或 Phascolarctobacterium 属」；三条在 included_table.tsv 的「说明」列均标注了「非 succinatutens」。若口径收紧为严格种级，纳入数应由 15 降为 12。

- **Zha 2023（rec 191）与 Zhang 2024（rec 208）纳入**：两者都在摘要中显式把该属/种与丙酸产量并置（191 有「结肠丙酸显著升高且与 Phascolarctobacterium 显著相关」的统计陈述；208 是「柑橘果胶促进琥珀酸利用菌 P. succinatutens 生长并伴随丙酸产量上升」），宿主为猪，属 F1 的关联级可提取数据。二者均为 association 级，不等于种级因果。

- **归为背景而未纳入的近似条目**：Wei 2026（rec 328，猪，P. succinatutens 丰度升高 + ZO-1/MUC1 升高，但两者无关联统计）、Zhang 2025（rec 307，江山黑猪，该属与丙酸/乳酸同向但无相关统计）、Kim 2026（rec 347，CDI 相关腹泻，该属减少但未测琥珀酸或竞争抑制）。三者共同缺的是「该菌/属与 F1–F3 终点之间的显式关联」，按 §5 规则归背景；若口径放宽为「同向共报即可」，纳入数应 +3。

- **Gao 2025（rec 302）归为背景**：有功能测定（P. succinatutens 缓解奶牛氧化应激），但终点抗氧化不属三项预设主张，处理方式与稿件对 Wang 2025 / Spiga 2017 的处理一致。

- **未纳入但值得注意**：Liébana-García 2025（rec 282）发表于 2025-05-06，差 9 天未越过 2025-05-15 阈值，故不出现在 new_since_20250515.md 的「新证据」里，但它确实按纳入标准被纳入，且稿件只把它当参考文献[15]、未列入 Table S1.1–S1.3。

## 12. 复现步骤与文件清单

~~~
# 1) 取数：4 式 x pageSize=1000 x cursorMark 分页，resultType=core 以带摘要
GET https://www.ebi.ac.uk/europepmc/webservices/rest/search
    ?query=("Phascolarctobacterium succinatutens" OR "P. succinatutens") AND (<域词>)
    &format=json&pageSize=1000&resultType=core&cursorMark=*
# 2) 去重：DOI > PMID > (source,id)
# 3) 逐条判定 -> screening_decisions.tsv（380 行，每行带 reason 与 flag）
~~~

| 文件 | 内容 |
|---|---|
| search_log.md | 本文件：检索式、日期、命中数、去重、四阶段计数、判定规则、交叉核对 |
| screening_decisions.tsv | 380 行逐条判定（decision / function / host / evidence_type / reason / flag / abstract_status） |
| included_table.tsv | 15 条纳入清单（作者年份 / DOI / 宿主 / 功能 / 是否原有 + 3 列补充） |
| new_since_20250515.md | 2025-05-15 之后符合纳入标准的研究与层级影响评估 |
| work/raw_[ABCD].json | 四条检索式的原始 API 返回，可离线复核命中数与摘要 |
| work/rows.json、work/dedup.json | 归一化后的 380 条记录与去重映射 |
