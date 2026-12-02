Supplementary Data 3 — Genome sequence comparisons behind Table S2

对应正文：Methods 中 Table S2 的说明、Supplementary Methods S1。

内容：
  blast/                          BLAST+ 2.17.0 的原始输出
    blast_version.txt             版本与运行日期（2026-12-01）
    YIT_vs_JCM.blastp.tsv         全蛋白组互打（YIT 12067 → JCM 30894）
    JCM_vs_YIT.blastp.tsv         反向
    rbh_*.tsv                     双向最佳命中表
    tblastn_PduCDE_vs_*.tsv       pduCDE 检索（YIT、JCM）与其宽松重跑
    tblastn_PduCDE_vs_LT2_*.tsv   阳性对照（沙门菌自身，应命中）
    tblastn_processcontrol_*.tsv  流程对照（ScpA 蛋白回打两株基因组）
    md5_verification.*            三个 RefSeq 组装的官方 md5 校验记录
  Supplementary_Methods_BLAST.md   BLAST 参数、命令与结果来源（对应 Supplementary Methods S1）
  smith_waterman/                  独立的 Smith–Waterman 流程（用于交叉验证 BLAST 结果）
    Supplementary_Methods_Alignment.md   k-mer 预筛 + PairwiseAligner 的方法、参数与 E 值公式
    Table_S2_new.tsv                     该流程生成的同内容数据表（便于逐格比对）
    REPORT.md                            与旧表的逐项差异与异常
    scripts/                             可重跑的 5 个步骤脚本
    outputs/                             该流程的**明细输出**：每个查询的 k-mer 候选表、
                                         无预筛全扫结果、逐基因定位、CoA 转移酶配对矩阵
                                         与三份汇总 JSON（审查要求的可追溯材料）

两套方法的一致性：identity 差异 ≤0.2 个百分点，源于空位列是否计入分母；结论相同。

注意：三套 RefSeq 组装本身（约 10 MB 压缩）未随附，按登录号可从 NCBI 重新下载；
      md5_verification.txt 给出了当时校验的官方 md5，可据此确认取到的是同一版本。
