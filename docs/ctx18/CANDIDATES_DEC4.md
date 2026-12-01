# DEC4 候选数据：多供体单细胞 total-RNA（2026-12-01）

作者 2026-12-01「再找单细胞数据」。目的：在 TS（单一供体 TSP33）之外，复核 DEC2-H1（Decima 在 total-RNA 下对 lncRNA 的跨细胞类型特异性预测更差，校正后 −0.108）。只看了元数据与文件清单，没有下载任何表达数据。

## 要求
人；随机引物 / total-RNA；多个供体；有细胞类型注释；能对上 Decima 的细胞类型；公开可下载。

## 检索结果
| 候选 | 方法 | 样本 | 可得性 | 判断 |
|---|---|---|---|---|
| **snHH-seq 泛癌**（Chen 等，Adv Sci 2024，PMC10837386） | 液滴 + 随机引物，单细胞核 total RNA（含内含子） | 33 位患者（BRCA 4、COAD 2、READ 1、ESCA 3、STAD 1、HCC 5、ICC 4、LUAD 7、Glioma 5、AML 2），冷冻肿瘤，约 73 万个核 | figshare 10.6084/m9.figshare.22256212，CC BY 4.0；每人一个 raw counts h5ad（17–883 MB）+ 细胞注释 csv 103 MB；共 9.52 GB | **首选**：唯一公开、多供体、带注释的人 total-RNA 单细胞数据 |
| TS total-RNA（TSP33） | Smart-seq-total 类 | 1 位供体 | 已用（DEC2） | 无法自身复核 |
| STORM-seq（GSE181544、GSE296405） | 随机引物、去 rRNA，板式 | 输卵管上皮为主，供体少 | GEO | 细胞类型太少，不适合跨细胞类型相关 |
| snRandom-seq（HRA003712 等） | 随机引物 FFPE 单细胞核 | 主要是小鼠和细胞系，1 例人肝癌 | GSA-Human | 人样本不够 |
| Parse / SPLiT-seq 公开数据（如 PBMC 多供体） | oligo-dT 与随机六聚体两种引物，靠第一轮条形码区分 | 多供体，但多为 PBMC | 要从 FASTQ 重新拆两种引物 | 备选：同一细胞内 poly(A) 对 total 的配对对照，代价大（原始数据几十至上百 GB） |
| TAR-scRNA-seq 泛癌 lncRNA（Nat Methods 2026） | 普通 10x 3′ 数据重分析 | — | — | 不是 total-RNA，排除 |

## snHH-seq 的局限
- 肿瘤样本：只用非恶性细胞（T、B、浆细胞、髓系、成纤维、内皮等）对 Decima 健康或对应疾病轨道；恶性细胞去掉。
- 单细胞核：核内 RNA 为主，与 TS 的 Cells 不同；这本身也是 total-RNA 的一种测量。
- 中国医院冷冻样本，与 Decima 训练数据人群不同。

## DEC4 草案（未冻结，等作者批准下载后再写正式协议）
- **步骤 0（103 MB）**：只下细胞注释 csv，统计每位患者的非恶性细胞类型及细胞数，对上 Decima cell_type。门槛：至少 8 位患者、每人至少 5 个对得上的细胞类型（每类 ≥ 50 个核）。不过 → 停，不下 h5ad。
- **步骤 1（约 9.4 GB）**：下 h5ad，按患者 × 细胞类型做伪 bulk，log1p(CPM)。
- **指标**：每位患者内，每个基因跨细胞类型的 Pearson（Decima 预测 vs 实测）；跨患者取中位。
- **阳性对照（吸取 DEC3 教训，先于 lncRNA 门槛）**：Decima 留出蛋白编码基因的中位 r ≥ 0.15（DEC2 为 0.24）。不过 → 检验无分辨力，停，不读 lncRNA 结果。
- **R1**：与 DEC2-H1 同一模型（is_lnc + 表达、SD、长度），系数 ≤ −0.05 且 CI < 0 → 复现。另报逐患者系数的符号一致比例。
- 计算只用 CPU，ont 上约 1 小时，无花费。
