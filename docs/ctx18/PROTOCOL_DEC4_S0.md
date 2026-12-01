# PROTOCOL_DEC4 步骤 0：snHH-seq 细胞注释审计（2026-12-01）

作者 2026-12-01 批准步骤 0（只下载细胞注释表）。候选与 DEC4 草案见 `CANDIDATES_DEC4.md`。

## 数据
- figshare 10.6084/m9.figshare.22256212（CC BY 4.0），只下载 `hhseq_all_cell_anno_latest.csv`（103,442,047 字节，md5 a1e0fd5c3bca6cbfa2d0bee13cc19f9e），存 ont `~/ncrna-annot/data/ctx18/hhseq/`。不下载任何 h5ad。

## 做法
1. 先只列出注释表的列名、患者 ID、细胞类型标签及其总数（不分患者统计）。
2. 根据标签名写死「标签 → Decima cell_type」对应表（脚本里的字典）；恶性 / 肿瘤 / 未知 / 混合 / 双细胞类标签一律不对应。对应表写定后再做第 3 步。
3. 按患者统计对得上的细胞类型及各自核数。

## 门槛
- 「合格患者」：至少 5 个对得上的细胞类型、每类 ≥ 50 个核。
- 合格患者 ≥ 8 → 步骤 0 通过，提交下载 h5ad 的请求（约 9.4 GB，需作者批准）。
- 合格患者 < 8 → 停，不下 h5ad，Decima 复核按现有结果关闭。
- 另报：每位患者的细胞类型数、总核数；对上的 Decima cell_type 在 Decima 里的轨道数。
