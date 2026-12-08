Supplementary Data 2 — Evidence-value model

对应正文：Methods 的 Evidence-value model 小节、Results 第 5 节、Figure 4、Supplementary Methods S2、Supplementary Table S3。

内容（model/ 下，与生成结果时的输入逐字节相同）：
  model/model.py              模型主程序；**只读下面两份 TSV**，不写回输入
  model/edges.tsv             23 条边：关系与方向、宿主/菌株/条件、支撑研究与设计、直接性、prior_p 与区间、先验依据注
  model/assumptions.tsv       **158 行**完整登记表（Table S3 收录驱动排序的 70 行，其余随此文件）
  model/results/              27 个结果表：单设计与条件信息增益、边价值、Fréchet 支持区间、证据账本、
                              逐参数敏感性扫描、1500 次随机抽样、翻转阈值、自检输出
  model/MODEL_METHODS.md      公式、假设、自检、局限、复现
  model/superseded/          SUPERSEDED_Figure_model_3panel.png/pdf：拆分前的旧三合一图，**不是**发表的 Figure 4/5
  figure_scripts/            Figure 4 与 Figure 5 的绘图脚本（输出到 figure_scripts/output/）
    Figure4_network.py         机制网络；输入 ../model，输出 output/Figure4_network.png
    Figure5_priority.py        实验优先级；输入 ../model 与 ../conditional_eig
  conditional_eig/            **条件预期信息增益**（数值以该目录 results/ 下的表为准）
    conditional_eig.py          计算脚本；只读导入 model/model.py 的核心，不重复定义模型
    assumptions_addendum.tsv    14 行结构性声明（配对、参照对、共享边政策、MC 参数）
    results/conditional_eig.tsv 93 行长表：每主张的 I(D1) / I(D2) / I(D2|D1) / I(D1|D2) / 重叠
    results/conditional_eig_selfcheck.txt  148 项自检 + 20 万次生成式抽样复核
    MODEL_METHODS_ADDENDUM.md   定义、依赖建模（含两种错误做法）、局限
    FIGURE4_UPDATE.md           关于旧合图面板 B 的历史建议（已随拆图失效）

复现：
  cd model && python model.py          # 只读两份 TSV，重写 results/ 与图
  cd conditional_eig && python conditional_eig.py   # 约 3 秒；读取 model/ 的核心，写 results/

**可替换性已经过往返验证**：把 assumptions.tsv 里 q_transfer 从 0.28 改为 0.38 会改变全部 EIG 与主张后验；
改回 0.28 后结果哈希与 assumptions.tsv 均逐字节复现。表注中的这一说法是实测的，不是声称的。

重要提示：登记表里没有任何一行来自已发表估计（LITERATURE = 0；ASSUMED 101 / DERIVED 43 / STRUCTURE 8）。
这是一份可替换的假设登记，不是校准结果。模型报出的是**所述先验、网络结构与独立边假设下的模型概率**，
不是生物学真实值；EIG 只在独立边口径计算；旧实现（以 min(p) 为支撑、扰动重抽平均）不满足后验均值一致性，其残差已按概率尺度披露在 SI。
