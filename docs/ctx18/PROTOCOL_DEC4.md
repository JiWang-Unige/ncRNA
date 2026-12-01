# PROTOCOL_DEC4 步骤 1：多供体单细胞核 total-RNA（snHH-seq）上复核 DEC2-H1（2026-12-01）

作者 2026-12-01 批准下载；同日起作者不再逐步审核（见 LOG）。本协议在计算任何 Decima 与 snHH-seq 的比较之前冻结。此前只看了：注释表的标签与计数（步骤 0）、一个 h5ad 的结构（细胞 × 基因符号，raw counts，无 obs / var 列）、基因符号与 Decima 表的重合数（16,866 / 18,457）。

## 1. 数据
- 步骤 0 合格的 21 位患者的 `*_raw_counts_intron_exon.h5ad`（figshare 22256212，md5 逐个核对），共 7.08 GB；细胞注释 `hhseq_all_cell_anno_latest.csv` 的 `Type`。
- 上下文 = 患者 × 已对应细胞类型（步骤 0 的 `MAP`，原样沿用），每个上下文 ≥ 50 个核。
- 实测：上下文内 raw counts 求和 → CPM（分母为该上下文全部基因的总计数）→ log1p。
- Decima 预测：补充文件 1 的 `layers/preds`（集成），只用 healthy 轨道；一个细胞类型对应多个 Decima cell_type 时，取所有对应轨道的平均。
- 基因：按符号对上 Decima 表；biotype、长度用 Decima 表自带的 `gene_type`、`gene_length`；只留 lncRNA 和 protein_coding。

## 2. 指标
- **主指标**：先在每位患者内对实测和预测各自去均值，再把所有上下文合起来，每个基因求跨上下文的 Pearson r（反映细胞类型间的差异，扣除患者整体水平）。
- 基因纳入：≥ 10 个上下文中 CPM ≥ 1；去均值后实测 SD > 0。
- 协变量（与 DEC2-H1 相同）：log10 平均 CPM、去均值后实测 SD、log10 基因长度。

## 3. 门槛（基因 bootstrap 2000 次，95% CI，seed 0）
- **P0 阳性对照（先判）**：Decima 留出（test + val）蛋白编码基因的中位 r ≥ 0.15。不过 → 检验无分辨力，停，lncRNA 结果只记录不解读。
- **R1 复核 DEC2-H1**：留出基因上 r ~ is_lnc + cr(log 平均, 4) + cr(SD, 4) + log 长度。系数 ≤ −0.05 且 CI 上限 < 0 → 复现；−0.05 < 系数 ≤ −0.02 且 CI < 0 → 灰区；否则不复现。
- 另报（不进门槛）：train 基因系数；逐患者（≥ 6 个上下文）同一模型的系数及其为负的比例；只用肺腺癌 7 位患者的系数；未去均值版本。

## 4. 决策
- P0 过、R1 复现 → Decima 在 total-RNA 下的 lncRNA 差距在多供体数据上成立；下一步评估微调可行性（开源 Decima + total-RNA 伪 bulk），自行推进，但花钱的算力仍先问作者。
- P0 过、R1 灰区或不复现 → DEC2-H1 只是单供体现象，Decima 盲区关闭。
- P0 不过 → 记为「检验无分辨力」，Decima 盲区关闭（两套外部数据都无法复核）。
- 已知局限：肿瘤旁非恶性细胞，非健康组织；单细胞核（核内 RNA 为主）；Decima 同一细胞类型在不同患者间预测相同，变化只来自细胞类型。
- 结果只读一次；脚本运行前冻结（sha256 见 `PROTOCOL_DEC4.sha256`）。
