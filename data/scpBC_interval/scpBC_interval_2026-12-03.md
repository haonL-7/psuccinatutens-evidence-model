# scpB–scpC 之间 3,986 bp 区间两两比对（2026-12-03）

## 一、产物文件
/mnt/work/PS_scpBC_interval.fa     3,986 bp（PS Chromosome1:1930965-1934950，已反向互补，可直接与 YIT 比对）
/mnt/work/YIT_scpBC_interval.fa    3,986 bp（NZ_GL830888.1:64173-68158，正向）
/mnt/work/PS_scpBC_interval_plus.fa 3,986 bp（PS 原始基因组方向，用于取基因坐标）
/mnt/work/alignment.txt            全局比对（parasail），60 bp/行
/mnt/work/interval_proteins.faa    区间内 4 个 YIT 蛋白
/mnt/cos/artifacts/                同上（交付副本）

## 二、核心结果
- orientation A（PS 反向互补 vs YIT 正向）：**同一性 99.950%**，比对长度 3,986，mismatches=2，**gaps=0（0 个 gap event，gap 总长 0）**
- orientation B（都正向）：44.43%，4,304 列、2044 gap 列、430 个 gap 事件 → 反向互补才是正确方向，正向无同源性
- orientation C（YIT 反向互补 vs PS 正向）：99.950%，与 A 等价
- BLASTn 2.16.0 独立复核（-word_size 11 -dust no）：pident 99.950, length 3986, mismatch 2, gapopen 0, gaps 0, **evalue 0.0, bitscore 7350**
- 打乱序列零假设（n=20, seed 42）：同一性 46.40%（45.00–47.26%）→ 实测高出 53.5 个百分点
- 判定：**明确同源（yes）**。99.95% + 零 gap + E=0.0，远超 95% 阈值

## 三、两处 SNP 的落点
| 位置（YIT） | PS 对应 | 上下文 |
|NZ_GL830888.1:64409|PS Chromosome1:1934714|RS06015 上游，距 CDS 起点（64436）26 bp，属 263 bp 的 scpC–RS06015 间隔内|
|NZ_GL830888.1:65224|PS Chromosome1:1933899|RS06015 第 263 号密码子第 3 位：YIT GGC→PS GGT，**同义（Gly→Gly）**|
→ 3,986 bp 内 4 个 CDS 的编码序列**没有一个非同义替换**；区间内核酸差异仅 2 处，且都在第 3 位/间隔区。

## 四、区间内的基因（YIT GFF 直接读取，均在 + 链）
| locus_tag | gene | product | CDS 起止 | 长度 | aa |
|HMPREF9443_RS06015|—|acyl-CoA mutase large subunit family protein|64,436–66,085|1,650|549|
|HMPREF9443_RS06020|—|cobalamin B12-binding domain-containing protein|66,122–66,511|390|129|
|HMPREF9443_RS06025|meaB|methylmalonyl-CoA mutase-associated GTPase MeaB|66,593–67,531|939|312|
|HMPREF9443_RS06030|mce|methylmalonyl-CoA epimerase|67,566–67,997|432|143|
（区间两端：scpC RS06010 止于 64,172；mmdA RS06035 起于 68,159）
审阅意见提到的 B12-binding / meaB / epimerase **三个都对**，另多一个 acyl-CoA mutase 大亚基（RS06015）。
4 个 CDS 合计 3,411 bp = 区间的 85.6%；区间本身**不是基因间区**。

## 五、猪源株 PS 侧（无注释，用坐标转移 + 序列验证）
| locus_tag | PS Chromosome1 | 链 | nt 长度 | aa | 蛋白与 YIT |
|RS06015|1,933,038–1,934,687|−|1,650|549|**100% 一致**|
|RS06020|1,932,612–1,933,001|−|390|129|**100% 一致**|
|RS06025|1,931,592–1,932,530|−|939|312|**100% 一致**|
|RS06030|1,931,126–1,931,557|−|432|143|**100% 一致**|
四个 ORF 均 ATG 起始、TAA 终止、无内部终止密码子。
方法：区间整体反向互补比对得到逐位对应 → 坐标转移 → 翻译核对。
tblastn 2.16.0 独立复核：4 个蛋白对 PS 区间 6 框，全部 pident 100.000、0 gap、E=0.0/5.5e-83/5.6e-96，sframe −1/−3，起止与上表一致。

## 六、逐基因核酸一致性（全局比对）
| gene | aln | ident% | mismatch | gap |
|scpC|1,539|99.87|2|0|
|RS06015|1,650|99.94|1|0|
|RS06020|390|100.00|0|0|
|RS06025 meaB|939|100.00|0|0|
|RS06030 mce|432|100.00|0|0|

## 七、基因间间隔（两株完全相同）
scpC→RS06015 263 bp；RS06015→RS06020 36 bp；RS06020→RS06025 81 bp；RS06025→RS06030 34 bp；RS06030→mmdA 161 bp。
坐标差与间隔差在算术上完全闭合（263+1650+36+390+81+939+34+432+161 = 3,986；差值 = 2×3+2×3+2×3+2×3 = 24 = 2×(1650+939−1539−936)）。

## 八、区间与区块的定义（与 Figure 1 对应）

两个长度指的不是同一段序列，正文与图中务必区分：

| 名称 | 长度 | 起点 → 终点 | 构成 |
|---|---|---|---|
| **区间**（the 3,986-bp region between scpB and scpC） | **3,986 bp** | scpB 末位 + 1 → scpC 首位 − 1；PS Chromosome1:1,930,965–1,934,950 | 四个基因 3,411 bp + 五个间隔 575 bp |
| **区块**（the six-gene block） | **7,025 bp** | scpB 首位 → scpC 末位；PS Chromosome1:1,929,465–1,936,489 | scpB 1,500 + 区间 3,986 + scpC 1,539 |

模式株对应位置：区间 NZ_GL830888.1:64,173–68,158（3,986 bp），区块 62,634–69,658（7,025 bp）；scpC 止于 64,172、mmdA（scpB）起于 68,159。

链方向：猪源株该区块在 **− 链**，模式株在 **+ 链**；两株比对时猪源株区间已反向互补（见 §一 orientation A）。

## 九、两处「差异」不要混用

| 对象 | 层面 | 性质 |
|---|---|---|
| 区间内 RS06015 第 263 号密码子 GGC→GGT | 核酸 | **同义**（Gly→Gly） |
| 区间内另一处，位于 scpC–RS06015 间隔 26 bp 处 | 核酸 | 非编码 |
| **scpC 本身**（不在区间内）512 aa 中的一处替换 | 蛋白 | **非同义 P323S** |

正文写 "scpC 99.8%（512 个残基中一处替换）" 时指的是第三行；写 "区间内两处替换" 时指的是前两行。两者对象不同，不可互相引用。
