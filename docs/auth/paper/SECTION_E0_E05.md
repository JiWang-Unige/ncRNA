# 并入 AUTH 短文：方向 C 的 E0 与 E0.5（2026-11-25）

> 来源：方向 C 会话「C检查：分层 ncRNA 注释评价体系的新意与可行性」转达作者的决定（「你让他完成吧」）。方向 C 按冻结规则在 E0.5 停止（门槛 F 不过），按 `PROTOCOL_E05.md` 第 8 节，E0 与 E0.5 并入 AUTH 短文，形式是一张补充图加一段正文。
> 材料（只读，没有改动）：`15_layered_benchmark/` 下的 `RESULT_E0.md`、`RESULT_E05.md`、`e05/E05.json`、`e0/E0.json`、`discussion/ROUND1_ChatGPT_E0.md`。E0.5 冻结提交 `4152d2a`，结果提交 `a273142`（都只在本地仓库）。
> 新产物（本目录 `figS_sirv/`）：
> - `sirv_items.py`：用冻结的 `e05_linkage.py`（sha256 `ca019e4f…`，已核对）在 SIRV 读段上逐项重算真值和诱饵。汇总与 `E05.json` 完全相同（真值可评价 59/61、J = 1.00；诱饵 1,442 个，其中可评价且边际全支持 1,386 个，J = 80 个 = 0.058）。只是描述，不涉及任何门槛。
> - `sirv_items.tsv`：逐项结果；`figS8_sirv.py` → `figS8_sirv_decoy.pdf / .png`。
> - `TableS3_linkage_by_submission.tsv`：11 个提交的逐项数值（来自 `E05.json` 和 `E0.json`，没有重算）。
> - ont 上的位置：`~/ncrna-annot/scripts/auth/paper/`、`~/ncrna-annot/outputs/AUTH/paper/figS_sirv/`。

## 放在哪里

- **结果**：在第 3 节（区域与分子口径不一致，Fig. 3）之后加一个短小节，引用 Fig. S8 和 Table S3。它把短文的核心区分（各部分分别有支持 ≠ 同一条分子）推广到长读长转录本发现：即使有长读长，只看起点、剪接、终点各自的支持也不能判断连接。
- **讨论**：在「对基准设计的启示」里加一句（见下文），不再重复数字。
- **补充材料**：Fig. S8、Table S3、补充方法一段；Table S1 增加 E0 和 E0.5 的预先写定门槛与判定。

## 措辞约束（写作时必须遵守）

1. **不是 lncRNA 特有**：蛋白编码位点格局相同（E0 的 G2 实质不成立，E0.5 的 pc 结果相同）。
2. **不叫 hierarchy / 分层评价框架**：L1–L5 是部分相关的几个评价维度，不是逐层嵌套的层级（L4 不要求 L3，L5 不要求 L2，L3 两端的支持可以来自不同分子）。
3. **排名反转 LRGASP 已定性报告**：我们只是定量化，不能写成新发现。
4. **「输出越多、边际全支持却没有单分子证据的比例越高」是看结果之后才注意到的**：只能写成观察，不能写成检验过的结论，不给 P 值或相关系数。
5. **62% 的损失来自输出数量**：两者连接精度相同，所以不能写成「Bambu 连接得更差」或「按 L5 选工具会选到差工具」。
6. **证据来源**：CapTrap 是同一细胞系的另一个文库，cDNA 提交没有用它，但它不是真值；J 只能说明「有一条分子从头到尾支持」，J = 0 不等于模型是错的（长转录本受读段长度限制）。

---

## 结果小节（英文正文）

### Marginal support of transcript parts does not establish their linkage in long-read transcript discovery

The distinction between supported parts and a supported molecule also applies when long reads are available. In a pre-registered audit of the eleven LRGASP WTC11 cDNA-PacBio submissions (Supplementary Methods; Table S1), we scored each multi-exon model against an independent full-length library from the same cell line (CapTrap-PacBio [CapTrap-seq]). We asked not only whether the model's transcription start site (TSS), every splice junction and its transcription end site (TES) were each supported by reads, but also whether at least one read carried the model's exact intron chain with both ends within 50 nt of the model's TSS and TES. On SIRV spike-ins this joint criterion separated real from rearranged transcripts that the marginal criteria could not (Fig. S8). All 59 assessable SIRV isoforms had a supporting read. We also built endpoint-swap decoys from the TSS of one isoform, the intron chain of a second and the TES of a third. All 1,386 assessable decoys were supported at every one of these parts, with at least as many end reads as the real isoforms (median 3,438 versus 2,408 reads at the 5′ end), yet only 80 (5.8%) had a single read spanning the whole model.

We then asked whether the metric used to choose a tool changes what is recovered. We restricted this analysis to 274 lncRNA loci where pairing is ambiguous, that is, loci with at least two read-supported TSS clusters and two read-supported TES clusters. Choosing the submission that ranks first on the reference-based full-transcript metric (Bambu) would recover 62% fewer molecule-confirmed lncRNA models than the submission that recovers the most (Spectra): 266 versus 700, with a 95% CI for the loss of 0.55–0.69 (Table S3). Spectra was also first on CAGE- and poly(A)-supported model ends, so choosing by that criterion would lose nothing. The loss reflected output volume rather than linkage accuracy:
- The two submissions confirmed the same fraction of their models (linkage precision 0.312 versus 0.308; difference −0.004, 95% CI −0.056 to 0.047).
- Spectra reported 2,276 models at these loci, against 853 for Bambu.

Protein-coding loci with ambiguous pairing showed the same pattern: the loss was 0.636 (0.628–0.645), and Spectra's linkage precision was lower than Bambu's (difference −0.077, 95% CI −0.085 to −0.068). The effect is therefore not specific to lncRNAs.

The two metrics also ranked the same submissions differently. Across these submissions, the reference-based metric and the experimental end-support criterion gave negatively correlated rankings (Kendall τ = −0.24 at lncRNA genes and −0.20 at protein-coding genes). The LRGASP consortium described this divergence qualitatively [LRGASP]; we only quantify it here. The criteria we compared are partly overlapping views of a model, not nested levels.

One further pattern was noticed only after seeing the results and was not tested. The four submissions with the largest outputs at the ambiguous lncRNA loci (1,141–3,417 models) had the four lowest stratum-adjusted fractions of marginally supported models that were confirmed by a single read (0.52–0.66). The other seven submissions had fractions of 0.73–0.84.

**讨论里加的一句（英文）**：

> The same separation holds within long-read transcript discovery: evidence that each part of a model is observed, even when it comes from full-length reads, does not show that the parts belong to one molecule, and benchmark rankings that reward reference agreement or marginal end support can differ by more than twofold in the number of molecule-confirmed models a user would recover without differing in linkage accuracy.

---

## Fig. S8 图注（英文）

**Figure S8. Marginal support of transcript parts does not establish their linkage: SIRV endpoint-swap decoys.**

**(A)** Construction of an endpoint-swap decoy within one SIRV gene. A decoy combines the TSS of one annotated isoform, the intron chain of a second and the TES of a third (combinations matching an annotated isoform within 50 nt at both ends were removed). Reads from different molecules can support its 5′ end, each of its junctions and its 3′ end separately, although no single molecule has this structure.

**(B)** Fraction of assessable items meeting each criterion in the WTC11 CapTrap-PacBio reads (minimap2, no annotation). An item is assessable if at least three reads have a 5′ end within 50 nt of its TSS and at least three have a 3′ end within 50 nt of its TES. The four criteria are:
- 5′ end: assessable, as above;
- all junctions: every intron observed in at least one read;
- 3′ end: assessable, as above;
- one read end to end: at least one read has the exact intron chain with both ends within 50 nt.

Truth: 59 of 61 multi-exon SIRV isoforms were assessable. Decoys: 1,386 of 1,442 were assessable, and all of them had every junction observed. One read covered the whole model for all 59 isoforms but for only 80 decoys (0.058).

**(C)** Reads at the 5′ and 3′ ends of assessable items (log scale; horizontal bar, median; vertical bar, interquartile range). Decoys were not less supported at their ends than real isoforms.

Data: ENCODE ENCSR309IKK; SIRV Set 4 annotation from LRGASP. Per-item values were recomputed with the frozen analysis code; the aggregates equal those of the pre-registered run.

## Table S3 表注（英文）

**Table S3. Molecule-level linkage audit of the LRGASP WTC11 cDNA-PacBio submissions.**

Columns:
- E0_L5 and E0_L3: E0 scores for lncRNA genes (harmonic mean of a model-level precision proxy and a gene-level recall proxy) on the reference-based full-transcript criterion (reference match, both ends within 50 nt) and on CAGE- plus poly(A)-supported ends of the same model.
- For lncRNA and protein-coding loci with ambiguous pairing:
  - models: reported multi-exon models;
  - M: assessable models with every junction observed;
  - J: models of M with a single read spanning the model;
  - adj_J_rate: J/M, directly standardized over nine strata of end-read support;
  - U_link: distinct molecule-confirmed models;
  - linkage_precision: U_link / models.

Confidence intervals in the text come from 1,000 resamples of 1-Mb genomic blocks.

---

## 补充方法（英文）

**Linkage audit of LRGASP submissions (E0, E0.5).** Both analyses were specified and frozen before any metric was computed (protocols and gates in Table S1); neither changed any result of the main analyses.

- **E0.** We re-ranked the public LRGASP challenge-1 evaluation outputs (SQANTI3-based `models_classification.txt`; WTC11, H1-mix and mouse ES; cDNA-PacBio and cDNA-ONT) on six gene-level criteria computed from the same models:
  - any model;
  - 5′ end within a CAGE peak;
  - 3′ end at a poly(A) site or with a poly(A) motif;
  - both ends supported in the same model;
  - a canonical, read-covered intron chain;
  - reference match.

  Gene biotypes came from the GENCODE v38 annotation distributed by LRGASP (LRGASP used v39). Recall used a leave-own-group-out consensus gene set. Rankings were compared with Kendall τ-b.
- **E0.5. Reads.** We aligned the WTC11 CapTrap-PacBio reads (ENCFF105WIJ, ENCFF212HLP, ENCFF003QZT) with minimap2 2.31 (`-ax splice:hq -ub --secondary=no`) without an annotation. We kept primary alignments with MAPQ ≥ 10 and at least one intron of ≥ 20 nt. Transcript strand was taken from the splice-site dinucleotides. A coordinate-offset calibration on one submission selected a (0, 0) offset (agreement 0.74; all other offsets ≤ 0.007).
- **E0.5. Definitions.** For each multi-exon model:
  - n5 and n3 counted reads whose 5′ or 3′ end lay within 50 nt of the model's TSS or TES;
  - a model was assessable if n5 ≥ 3 and n3 ≥ 3;
  - a model was marginally supported (M) if it was assessable and every intron was observed in some read;
  - a model was jointly supported (J) if it was M and one read had its exact intron chain with both ends within 50 nt.
- **E0.5. Ambiguous loci.** Loci with pairing ambiguity had at least two TSS clusters and two TES clusters of at least three spliced reads each (greedy 50-nt clustering).
- **E0.5. Metrics.** The joint-support rate J/M was directly standardized over 3 × 3 strata of n5 and n3. U_link counted distinct J models. Linkage precision was U_link divided by all reported multi-exon models at these loci. Confidence intervals came from 1,000 resamples of 1-Mb blocks (seed 20261125).
- **SIRV decoys.** Decoys combined, within a SIRV gene, the TSS, intron chain and TES of annotated isoforms, not all three from the same isoform. They had to keep at least 20 nt of terminal exon at each end, and decoys matching any annotated isoform within 50 nt at both ends were removed.

## Table S1 增加的两行（中文，供汇总表用）

| 分析 | 预先写定的门槛 | 判定 |
|---|---|---|
| E0（LRGASP 重排名） | G1 跨样本重复的显著反转；G2 lncRNA 特异（τ_lnc ≤ 0.3 且 ≤ τ_pc − 0.2，≥ 2 个样本）；G3 按 L5 选工具的选择代价 ≥ 20% 且 ≥ 300 个基因 | 形式上 G1–G3 通过；G2 实质不成立（小鼠 ES 没有可用的 CAGE 层，pc 反转同样多）。ChatGPT 评审：形式通过、科学上停止 |
| E0.5（分子连接审计） | A 可评价位点 ≥ 100；B SIRV 真值 J ≥ 0.80、诱饵 J ≤ 0.10；C 不同组校正 J_T 差 ≥ 0.10；D 选择代价 ≥ 20%；E 不只是两类工具之分；F 连接恢复最多者的精度高于被选工具 | A–E 通过，F 不通过（精度差 −0.004，CI −0.056 至 0.047）→ 方向 C 停止，并入本文 |

## 引用（PubMed 已核实）

| 用处 | 文献 |
|---|---|
| LRGASP（数据、评价输出、排名反转的定性描述） | Pardo-Palacios FJ et al. Systematic assessment of long-read RNA-seq methods for transcript identification and quantification. *Nat Methods* 2024;21:1349–1363. PMID 38849569, doi:10.1038/s41592-024-02298-3 |
| CapTrap-seq（独立全长文库） | Carbonell-Sala S et al. CapTrap-seq: a platform-agnostic and quantitative approach for high-fidelity full-length RNA sequencing. *Nat Commun* 2024;15:5278. PMID 38937428, doi:10.1038/s41467-024-49523-3 |
| TSS–剪接链–TES 三元组（Cerberus；讨论中说明「三元组」概念已有） | Reese F et al. The ENCODE4 long-read RNA-seq collection reveals distinct classes of transcript structure diversity. *bioRxiv* 2023. PMID 37292896, doi:10.1101/2023.05.15.540865 |
| 读段层面的质量控制（竞争工作） | Keil N et al. Quality assessment of long read data in multisample lrRNA-seq experiments using SQANTI-reads. *Genome Res* 2025;35:987–998. PMID 40032587, doi:10.1101/gr.280021.124 |
| 内源对照基准（最直接的竞争；它用单异构体基因，多异构体位点上的配对仍是缺口） | Liu T et al. TUSCO: benchmarking transcriptome reconstruction with endogenous single-isoform controls. *Nat Commun* 2026;17. PMID 42026080, doi:10.1038/s41467-026-72089-1 |

讨论里建议加半句定位：「TUSCO 与 SQANTI-reads 分别用单异构体基因和读段层面的指标评价重建质量；我们关注的是多异构体位点上各部分分别有支持、但连接没有单分子证据的情况。」

## 中文要点（给作者）

- 补充图 S8 说明：SIRV 上，「端点交换」诱饵的起点、每个剪接点、终点都有读段支持，两端读段甚至比真值还多，但只有 5.8% 有一条读段从头到尾支持；真值是 100%。所以各部分分别有支持，不足以判断它们是否属于同一条分子。
- 正文一段说明：在 LRGASP WTC11 PacBio 提交上，按参考完整转录本指标选工具（Bambu），会比 Spectra 少恢复 62% 经 CapTrap 单分子证实的 lncRNA 模型（CI 0.55–0.69）。但两者连接精度相同（0.312 对 0.308），差异全部来自输出数量（853 对 2,276 个模型）。按端点证据（L3）选工具不会有这个损失；蛋白编码位点格局相同。
- 排名反转 LRGASP 已定性报告，这里只定量；不叫 hierarchy；输出量与单分子证实比例的关系只作为事后观察。

## 待补提交（Baobab 维护期间，2026-11-25）

Baobab 的 `common/ncrna-annot` 目录目前不可见，按惯例先放在 ont 和本地，Baobab 恢复后补提交到仓库的 `scripts/auth/paper/`（短文材料 `10_AUTH/paper/` 本来就只在本地）。本地与 ont 两份逐字节相同：

| 文件（ont 路径） | sha256 |
|---|---|
| `scripts/auth/paper/sirv_items.py` | `6ba5272007d1bd8033eb5d203dfa2e1c03b68b42daa411acd579eb37cbe04974` |
| `scripts/auth/paper/figS8_sirv.py` | `f4dd768b0abda6b128cef44a41b7cb0dd6c447d30f47e6c0af0bb160eee84ac5` |
| `outputs/AUTH/paper/figS_sirv/sirv_items.tsv` | `b4299ee6b05ace072aec4fc06ddfafd5bc49113c38b7d7f7c0a8316c153b68b4` |
| `outputs/AUTH/paper/figS_sirv/figS8_sirv_decoy.pdf` | `61398989ff7636c7054c39d997e69a38c838f751ee48172bdb357d3c6fbfdb96` |
| `figS8_sirv_decoy.png`（本地） | `4f1d9e32e32687c7cc2f2500698209372fd47503736735541a94f39fa6a8e7f6` |
| `TableS3_linkage_by_submission.tsv`（本地） | `d151858494f3d770ba10dbfa04ebd6bcee543e3ab86fec2f84c40c59400c9dc0` |

作图环境：ont `~/envs/rnafate`（重算，pandas 3.0.6）与 `~/envs/lrtools`（matplotlib 3.11.2）。
