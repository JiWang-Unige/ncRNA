<!-- 第三方模拟审稿：ChatGPT 临时聊天（不个性化、不在项目里、思考强度「高」，思考 1 分 37 秒），2026-12-04。偏离：内置浏览器无法上传 PDF（页面安全策略挡住本地文件、粘贴文件失败、ChatGPT 桌面应用的访问请求被拒），所以只给了正文、表 1 和图注的纯文本，没有图片。下面是回复原文（表格转成了 | 分隔）。 -->


临时聊天
你说：
粘贴的文本 (1).txt
文档
Please write the referee report described in the attached text, following its instructions exactly.
思考了 1m 37s
已分析
已分析
已分析
已分析
ChatGPT 说：
Referee report

Manuscript: Locus-level transcript detection does not guarantee accurate molecular endpoint pairing

Scope of review: I have reviewed the main manuscript, Methods, Table 1 and figure legends. The figure images and supplementary materials were not supplied. Where an assessment depends on those materials, I indicate this explicitly. No external literature search was conducted, as requested.

1. Summary of the manuscript

The manuscript investigates whether improvements in locus-level transcript detection from unlinked CAGE and 3′-end sequencing evidence translate into more accurate molecular endpoint pairing. Using WTC11 and H1 cells, the authors demonstrate that a logistic-regression model substantially improves locus-level discrimination but performs worse than a simple strongest-3′-end rule when evaluated against molecule-linked endpoints. Across three cell lines and two molecular assays, the strongest-end rule achieves 70.5–85.0% Top-1 accuracy in eligible non-coding start groups, while conditional logistic models provide relatively modest observed improvements. Additional analyses using SIRV decoys and LRGASP submissions are presented to support the argument that transcript annotation benchmarks should distinguish marginal evidence for transcript components from evidence of their molecular linkage.

2. Overall assessment and journal-specific recommendations
Bioinformatics — Original Paper

Criterion
 | 
Assessment

Novelty
 | 
Moderate

Significance
 | 
Moderate to high

Methodological soundness
 | 
Promising but insufficiently established

Generalizability
 | 
Limited to moderate

Recommendation
 | 
Major revision

The manuscript addresses a meaningful computational genomics problem. Its most interesting contribution is not the observation that separately measured transcript ends cannot uniquely identify molecular isoforms, which is already established and appropriately acknowledged in [I3]. Rather, it is the empirical demonstration that optimization for one annotation objective can actively degrade performance on another, even when the underlying evidence and candidate sets are shared.

The replicated reversal of performance in WTC11 and H1 is potentially publishable in Bioinformatics. The manuscript is also strengthened by its use of a genuinely simple baseline, chromosome-level holdouts, a second molecular assay and explicit reporting of uncertainty.

However, the present computational investigation is narrower than its broader conclusions suggest. In particular, it does not yet establish whether the observed reversal is a general consequence of locus-level optimization, a consequence of the specific training labels and decision pipeline, or an idiosyncrasy of one logistic-regression model. The distinction between these explanations is central to the methodological contribution.

For an Original Paper in Bioinformatics, I would require more substantial analysis of the objective mismatch, stronger characterization of the evaluation population, and a more convincing demonstration of the practical consequences for transcript annotation and benchmarking.

I would not recommend rejection at this stage because the central observation is interesting, reasonably well supported within the reported experiments, and potentially capable of supporting a strong paper after reanalysis.

BMC Bioinformatics

Criterion
 | 
Assessment

Novelty
 | 
Moderate to good

Significance
 | 
Good

Methodological soundness
 | 
Generally plausible, with important unresolved issues

Generalizability
 | 
Adequate for a carefully delimited empirical study

Recommendation
 | 
Major revision

The manuscript is a good thematic fit for BMC Bioinformatics as an empirical evaluation of annotation objectives and computational benchmarking. The lack of a substantially novel algorithm is less problematic when the principal contribution is a systematic demonstration of an evaluation failure.

The combination of independent molecular evidence in WTC11, transfer to H1, validation of the strongest-end baseline using TIF-Seq2, and the SIRV control is persuasive in outline. Nevertheless, the evaluation design, handling of incompletely observed molecular labels, interpretation of the conditional models, and fairness of the locus-level comparisons require clarification or additional analysis.

For this journal, a more narrowly framed conclusion supported by rigorous analyses of the existing data would likely be sufficient. I do not consider generation of an additional experimental dataset an essential prerequisite for publication.

Overall judgment: The paper has a publishable central result, but it currently moves too quickly from a convincing example of objective mismatch to more general claims about the limits of learning from unlinked endpoint evidence. The former is substantially better supported than the latter.

3. Major concerns

Classification of requested revisions:

(W) Wording, interpretation or reporting clarification only.

(A) New computational or statistical analysis of existing data.

(E) Additional experimental data.

Major concern 1. The manuscript does not sufficiently distinguish objective mismatch from model-specific failure

Location: [I3], [I4], [R2-2], [R2-3], [D1], [M3-1], [M4-1].

Classification: (A)

This is the most important scientific issue.

The authors demonstrate that their particular locus-level logistic-regression model performs worse than the strongest-end rule on molecular pairing. However, there are several possible explanations for this result:

The locus-level and molecular objectives are fundamentally different.

The locus-level training labels favour particular span geometries.

The globally trained model is poorly suited to within-group ranking.

The training populations differ between the two tasks.

The particular feature representation or model specification is responsible.

These explanations are not mutually exclusive, but the present analyses do not distinguish them.

Moreover, the locus-level model is trained to discriminate supported from unsupported units, whereas the pairing model is trained to distinguish molecularly supported from competing endpoints. The two definitions of a negative example are substantially different. This difference is potentially the mechanism underlying the result and deserves direct investigation rather than being treated merely as a methodological detail.

Required revision: Conduct a controlled comparison using the same training candidates, feature representations and ranking procedures, while varying the training objective.

At minimum, I would like to see the following design:

Training objective
 | 
Global classification
 | 
Within-start ranking

Locus-level support
 | 
Existing model or matched equivalent
 | 
Additional analysis

Molecular support
 | 
Additional analysis
 | 
Existing model or matched equivalent

Report both locus-level and molecular performance for each model. Where possible, use a common population of training groups with both kinds of labels available.

For Bioinformatics, I would additionally expect at least one alternative, reasonably regularized model family to establish that the result is not peculiar to the particular logistic-regression specification.

A large machine-learning architecture comparison is unnecessary. The important experiment is the controlled manipulation of the objective.

Major concern 2. The locus-level precision metric conceals a substantial unresolved fraction

Location: [A], [R1-1], [R1-2], [M3-2], Fig. 1c.

Classification: (A)

The headline improvement from 0.182 to 0.488 is calculated only among predictions classified as supported or unsupported. Most predictions are excluded from this denominator as undecided.

The Fig. 1 legend supplies sufficient information to reconstruct the following quantities:

Metric
 | 
Evidence rule
 | 
Locus-level model

Total predictions
 | 
1,316
 | 
658

Supported
 | 
93
 | 
103

Undecided
 | 
805
 | 
447

Unsupported
 | 
418
 | 
108

Precision among decided
 | 
18.2%
 | 
48.8%

Strict precision
 | 
7.1%
 | 
15.7%

Undecided fraction
 | 
61.2%
 | 
67.9%

Recall
 | 
29.8%
 | 
33.0%

Composition of locus-level predictions
Supported
Undecided
Unsupported

Evidence rule

1,316 predictions

7.1%

61.2%

31.8%

Locus-level model

658 predictions

15.7%

67.9%

16.4%

Reconstructed from the numerical counts in the Fig. 1c legend.

The improvement is real under the authors' operational definition, and it also persists under strict precision. However, the model produces an output in which approximately two-thirds of predictions remain unresolved by the reference evidence.

This substantially changes the interpretation of the headline precision. A reader could reasonably interpret 0.488 as indicating that approximately half of all reported units are validated, whereas only 15.7% are classified as supported.

Strict precision should not itself be interpreted as the true biological precision, since undecided predictions may be real. Nevertheless, it is an essential complementary measure.

Required revision:

Report decided precision, strict precision and the undecided fraction for every principal method in WTC11 and H1.

Provide paired confidence intervals for differences between methods under both precision definitions.

Investigate whether undecided predictions are systematically different between methods in expression, span length, read coverage or annotation status.

Qualify the precision value in the Abstract explicitly as precision among decided predictions.

The Methods already define strict precision, making its omission from the main Results particularly difficult to justify.

Dependency on unavailable material: Supplementary Fig. S1 may contain some of the necessary H1 results, but these cannot be assessed from the supplied manuscript. 
粘贴的文本 (1).txt
粘贴的文本 (1).txt

Major concern 3. The locus-level comparison conflates scoring, filtering and output volume

Location: [R1-1], [R1-2], [R1-3], [M3-1].

Classification: (A)

The model does considerably more than score candidate units. Its prediction pipeline includes:

Selection of the highest-scoring end per start.

Greedy removal of same-strand overlaps.

Removal of units overlapping coding genes.

Retention of a chromosome-specific top fraction, with 
𝑞
=
0.53
q=0.53.

The evidence rule instead pairs starts with a predetermined end and prioritizes candidates by CAGE tags. The Methods do not clearly establish whether all downstream filters are shared between methods.

The improvement may therefore reflect several decisions besides the learned locus-level score. Reducing the output volume from 1,316 to 658 predictions is itself a substantial intervention, even though the retained model predictions achieve slightly higher recall.

The recall-constrained cross-validation used to select 
𝑞
q is reasonable, but reporting a single operating point is insufficient to establish the magnitude and source of the improvement.

Required revision: Provide precision–recall curves, or an equivalent comparison across operating thresholds, for the evidence rule, strongest-end rule, best simple rule and learned model.

Compare methods under matched output volume, matched recall and identical downstream filtering. Include an ablation that separates the effect of end selection from the effect of unit rejection.

The strongest-end rule should also be evaluated as a locus-level baseline. Its omission is surprising given that it becomes the central comparator in the remainder of the manuscript.

For H1, report recall and output counts alongside precision. An increase in precision alone does not establish that the detection advantage transfers at a comparable operating point.

Major concern 4. The molecular evaluation applies to a highly selected population

Location: [A], [R2-1], [R3-1], [R3-2], [D2], [D4], [M4-1].

Classification: (A)

Only 261 of 3,856 WTC11 start groups with candidates qualify for molecular evaluation.

WTC11 molecular pairing evaluation
6.77%

261 / 3,856 groups

261 eligible
3,595 not evaluated

Eligibility is conditional on substantial local molecular coverage, at least one supported candidate end and at least one competing end. These requirements are defensible for evaluating a ranking problem, but they create a population that is unlikely to represent the general lncRNA annotation problem.

In particular, high molecular coverage may enrich for highly expressed transcripts with strong 3′-end signals, potentially favouring the strongest-end baseline. Requiring a supported candidate also excludes cases in which the candidate-generation procedure fails to recover any true endpoint.

Conversely, excluding groups without competing ends may remove easy cases. Thus, the direction of the overall selection effect cannot simply be assumed.

Required revision: Provide a complete eligibility flowchart for all three cell lines, showing the number of groups removed by each criterion.

Compare eligible and ineligible groups by CAGE abundance, 3′-end abundance, number of candidate ends, transcript length, coding status and available molecular coverage.

Report candidate-set recovery separately from conditional ranking accuracy. In particular, quantify how often observed molecular pairings are lost because of the 20-end limit, 50-kb span limit, 200-bp minimum length or endpoint matching tolerance.

The paper must distinguish performance on an eligible ranking benchmark from performance on the broader annotation problem.

Dependency on unavailable material: Supplementary Table S4 and Supplementary Figs. S2–S3 may partially address this concern. Their adequacy cannot be determined without inspection.

Major concern 5. Absence of linking reads is not equivalent to absence of a molecular pairing

Location: [R2-1], [R2-3], [R4-3], [M4-1], [M4-2].

Classification: (A)

The molecular labels distinguish ends supported by at least two reads from competing ends supported by no reads. This is a useful operational definition, but it is not a definitive distinction between biologically correct and incorrect pairings.

Even with ten reads beginning near a start, a genuine low-abundance endpoint can easily remain unobserved.

For illustration, under an idealized independent sampling model, the probability of observing no reads from a genuine pairing with molecular frequency 
𝑝
p among 
𝑛
n reads is

𝑃
(
𝑋
=
0
)
=
(
1
−
𝑝
)
𝑛
.
P(X=0)=(1−p)
n
.
Illustration of incomplete molecular observation
Idealized sampling calculation, not an estimate fitted to the manuscript's data.
True pairing frequency

10%

Number of locally sampled reads

10

Probability of zero reads
34.9%
Probability of fewer than two reads
73.6%

At the minimum coverage of ten reads, a genuine pairing representing 10% of molecules would have approximately a 35% probability of receiving no observations and a 74% probability of failing the two-read support threshold.

This matters because selecting the strongest 3′ end is likely to favour abundant isoforms, which are also more likely to meet the molecular support threshold. The benchmark may therefore measure recovery of readily detectable pairings more strongly than recovery of all genuine pairings.

This does not invalidate the strongest-end result. It limits its biological interpretation.

Required revision: Repeat the principal comparisons across substantially different molecular coverage thresholds and support thresholds. Report group counts and uncertainty at each threshold.

Where replicate data permit, construct labels independently in individual replicates and quantify how often a competing end in one replicate is supported in another.

An analysis based on molecular read downsampling or saturation would be particularly valuable.

The authors must also explain the treatment of ends supported by exactly one read. These ends are neither supported nor competing according to the stated definitions. It is unclear whether they are retained in training, ranking and the random baseline.

Major concern 6. Top-1 accuracy does not establish recovery of transcript units or dominant molecular isoforms

Location: [I4], [R2-1], [R2-2], [R3-2], [D2], [M4-1].

Classification: (A)

The average WTC11 group contains 3.1 supported candidate ends. Consequently, the problem is not generally one of identifying a unique correct endpoint.

The Top-1 metric assigns equal success to selecting any supported end, irrespective of the number of molecules supporting it. A predicted pairing supported by two reads is counted identically to a pairing supported by hundreds of reads.

This metric is appropriate for asking whether a method can prioritize at least one observed pairing. It does not determine whether the method:

Identifies the dominant molecular isoform.

Recovers alternative endpoint pairings.

Correctly reconstructs the distribution of endpoint usage.

Produces a complete transcript catalogue.

Furthermore, the relatively high random accuracy in K562 indicates that many candidate ends are supported within the eligible groups. This complicates comparisons of raw Top-1 accuracy across datasets.

Required revision: Supplement Top-1 accuracy with a small number of informative ranking metrics, preferably including average precision or mean reciprocal rank, recall of supported ends at fixed 
𝑘
k, and accuracy for identifying the most frequently observed molecular end.

A particularly useful analysis would stratify groups according to the number of supported ends and the dominance of the most abundant molecular pairing.

The results should also be examined relative to the group-specific random expectation.

For completeness, the differences from random choice reported in Table 1 are:

Top-1 accuracy above random expectation
Strongest end
Within-start model
Locus-level model

WTC11

+44.0 pp

+44.4 pp

+34.4 pp

H1

+47.6 pp

+47.6 pp

+30.6 pp

K562, non-coding

+28.6 pp

+32.0 pp

K562, coding included

+34.2 pp

+39.7 pp

Calculated from the rounded values in Table 1; these are descriptive differences, not additional significance tests.

These additional evaluations would make the paper substantially more informative about the annotation applications invoked in the Introduction and Discussion.

Major concern 7. The conclusions concerning the limited value of learning are stronger than the statistical evidence

Location: [A], [I4], [R2-2], [R3-1], [R3-2], [R3-3], [D2], [D4], Table 1.

Classification: (A)

The manuscript is commendably transparent about the five-percentage-point margin and the inconclusive H1 result. However, this statistical caution is not maintained consistently in the broader narrative.

The relevant differences are:

Within-start model minus strongest-end rule
Paired Top-1 accuracy differences with reported 95% confidence intervals
Shaded region: the manuscript's ±5-point margin. Reconstructed from Table 1, not the unavailable Fig. 3.

WTC11

Within the ±5-point margin

H1

Inconclusive

K562 non-coding

Inconclusive

K562, coding included

Positive improvement

Only WTC11 provides convincing evidence, under the reported confidence intervals, against an improvement exceeding five points for the particular models tested.

H1 and non-coding K562 are inconclusive with respect to that margin. In K562 with coding loci included, the improvement is clearly positive, although its confidence interval does not establish that the true improvement exceeds five points.

There is also a distinction between demonstrating that a particular conditional logistic model provides little improvement and demonstrating that learning generally provides little improvement. The latter requires a substantially stronger investigation.

Required revision: State separate statistical conclusions for each dataset, including superiority, equivalence or inconclusiveness, according to the stated decision procedure.

Provide a justification for the five-point margin and assess the number of effectively independent genomic blocks contributing to the estimates.

To support the broader conclusion about learning, evaluate at least one flexible nonlinear or interaction-aware ranking model with training-chromosome-only model selection. A learning curve would also help distinguish insufficient training data from genuinely limited predictive information.

If these additional analyses are not performed, the manuscript should restrict its conclusions to the tested conditional logistic models.

Dependency on unavailable material: Supplementary Table S1 is essential for assessing the formal decision rules and whether the margin and testing procedure were genuinely fixed before evaluation. 
粘贴的文本 (1).txt

Major concern 8. The interpretation of the conditional logistic models is insufficiently developed

Location: [R2-2], [R3-3], [M3-1], [M4-1], [M4-2].

Classification: (A)

Several features of the within-start models require clarification.

First, a substantial subset of the 18 features describes properties of the start itself. These features are constant within a start group. Under an ordinary additive conditional logistic ranking model,

𝑃
(
𝑗
∣
𝑔
)
=
exp
⁡
(
𝛽
𝑇
𝑥
𝑔
𝑗
)
∑
𝑘
exp
⁡
(
𝛽
𝑇
𝑥
𝑔
𝑘
)
,
P(j∣g)=
∑
k
	​

exp(β
T
x
gk
	​

)
exp(β
T
x
gj
	​

)
	​

,

features that are constant across candidates within group 
𝑔
g cancel from the numerator and denominator.

Thus, the 18-feature within-start model does not necessarily have 18 informative ranking features. Start-level properties can influence the ranking only if the model includes appropriate interactions or another mechanism permitting start-dependent endpoint preferences.

Second, the manuscript does not explain how conditional logistic regression accommodates multiple supported ends in the same group. This is important because the choice of likelihood determines what is being optimized.

Third, the exact agreement between the five-feature model and the strongest-end rule in every WTC11 test group is noteworthy. It could indicate that end signal overwhelmingly dominates the other features, but it could also reflect feature scaling, regularization or details of model fitting.

Required revision: Provide the exact objective function, treatment of multiple positives, regularization, preprocessing, feature transformations and tie-breaking rules.

Report the fitted coefficients and their standardized contributions to within-group score differences. Identify which features are invariant within groups.

Include a signal-only conditional model and an interaction-aware model that allows start properties to modify the effect of end features.

These analyses could considerably strengthen the mechanistic interpretation of why the strongest-end rule is difficult to improve upon.

Major concern 9. The independence of the validation experiments requires clearer documentation

Location: [R1-1], [R1-3], [R3-1], [R3-2], [D4], [M1-1], [M2-1], [M4-1], [M6-1], Table 1 note.

Classification: (A)

The manuscript has a stronger validation design than many studies of this kind, but several different forms of independence are conflated.

In WTC11, the molecular labels are derived from a PacBio replicate not used to define the locus-level training labels. This is a meaningful strength.

However, the test chromosomes had already been examined for locus-level performance, and the comparison with the strongest-end rule was introduced after reading the WTC11 test set. The identical numerical results for the prespecified five-feature comparator and the strongest-end rule mitigate this issue, but they do not make the latter comparison prospectively specified.

In H1, four additional chromosomes are included in the test set. It is not stated whether any of these chromosomes were used to train the WTC11 model. If so, the evaluation remains a cell-line transfer experiment, but it is no longer uniformly a holdout of genomic regions.

Moreover, the exact H1 replicate allocation for locus truth and molecular truth is unclear, as is whether the H1 within-start model is trained within H1 or transferred from WTC11.

Finally, K562 provides independent assay support for the performance of the strongest-end baseline, but it does not independently replicate the central reversal of locus-level performance, because no locus-level model is evaluated in K562.

Required revision: Provide a dataset provenance and partition table indicating, for each experiment:

The input assays and replicates.

The locus-level truth replicates.

The molecular truth replicates.

The training, validation and test chromosomes.

Which models are trained locally and which are frozen transfers.

Whether the analysis is prespecified or exploratory.

For H1, report performance separately on the original five WTC11 test chromosomes and the four additional chromosomes.

The wording of the K562 replication claim must distinguish replication of the baseline result from replication of the locus-to-molecule performance reversal.

Dependency on unavailable material: Supplementary Table S1 may resolve several of these questions. Without it, I cannot fully assess the independence or prospective status of the experiments.

Major concern 10. The biological interpretation of the performance reversal is plausible but not demonstrated

Location: [R2-3], [R4-3], [D1].

Classification: (A)

The manuscript proposes that the locus-level model favours long, well-transcribed regions, whereas molecules frequently terminate at strong nearby polyadenylation sites.

The two examples in Fig. 4c,d are consistent with this explanation. However, two selected loci do not establish a systematic mechanism.

The cross-classification in Fig. 2c is particularly informative:
 | 
Molecule-supported
 | 
Not molecule-supported
 | 
Total

Matches truth locus
 | 
441
 | 
1,282
 | 
1,723

Does not match truth locus
 | 
364
 | 
1,568
 | 
1,932

Total
 | 
805
 | 
2,850
 | 
3,655

This demonstrates substantial discordance between the labels. It also shows that locus agreement is not completely uninformative about molecular support: 25.6% of locus-matching candidates are molecule-supported, compared with 18.8% of nonmatching candidates.

Those pooled rates are descriptive and may be confounded by differences between start groups. Nevertheless, they suggest that the relationship is more nuanced than simple opposition between the two objectives.

The central question is why the model's ranking reverses this potentially positive relationship.

Required revision: Examine groups in which the strongest-end rule succeeds and the locus-level model fails, and compare them with groups exhibiting the reverse outcome.

Quantify the differences in selected span length, relative end strength, internal starts, internal ends, coding overlap and locus reciprocal overlap.

Decompose the model score differences by feature contribution and determine whether particular features systematically favour locus agreement at the expense of molecular support.

An ablation removing span length and internal-site features would provide a direct test of the proposed explanation.

I also recommend estimating the association between locus-level and molecular support within start groups rather than relying exclusively on the pooled candidate contingency table.

Dependency on unavailable material: I cannot assess the representativeness, visual clarity or detailed genomic context of the two examples without the actual Fig. 4 images.

Major concern 11. The SIRV decoy analysis requires more rigorous construction and interpretation

Location: [R4-1], [D3], [M5-1], Fig. 4a,b.

Classification: (A)

The SIRV experiment is an appealing positive-control analysis. The observation that all assessable decoys satisfy the marginal support criteria, while only 5.8% satisfy the joint criterion, illustrates the distinction clearly.

However, the current definition of decoys is insufficiently precise.

Combining components from annotated isoforms that are not all from the same isoform does not necessarily produce an unannotated or incorrect transcript structure. Different isoforms can share starts, intron chains and ends. A nominal decoy could therefore reconstruct a genuine SIRV isoform exactly.

Different donor combinations can also produce identical resulting transcript structures.

In addition, some combinations may be geometrically incompatible with the donated intron chain. Such easily detectable structural artifacts would provide a weaker benchmark than biologically plausible alternative combinations.

Finally, the 50-nt tolerance for joint support complicates the interpretation of the 80 jointly supported decoys. The statement that most lie within 200 nt of the donor isoform does not establish how many are indistinguishable under the actual evaluation tolerance.

Required revision:

Deduplicate the resulting transcript structures and exclude all exact matches to annotated SIRV isoforms.

Document checks for strand and exon-chain compatibility.

Report the total number of generated, structurally valid, nonredundant and assessable decoys.

Stratify results by endpoint displacement from the closest true isoform and repeat the analysis across reasonable matching tolerances.

Characterize the 80 jointly supported decoys, including exact or near-exact matches to any true SIRV isoform.

The authors should also compare their custom marginal-support criterion with actual transcript quality-control metrics if they wish to draw conclusions about those metrics specifically.

The experiment supports the conceptual distinction between marginal and joint evidence. It does not, without further analysis, demonstrate that existing transcript quality-control tools would accept all these decoys as high-quality transcripts.

Major concern 12. The LRGASP analysis does not yet establish a meaningful failure of benchmark-based tool selection

Location: [R4-2], [D3], [M5-1].

Classification: (A)

The reported 62% reduction in recovered molecule-confirmed models is potentially striking but is almost entirely explained by differences in output volume, as the authors acknowledge.

Using the rounded values supplied in the text:

Measure
 | 
Bambu
 | 
Highest-recovery tool

Reported models
 | 
853
 | 
2,276

Linkage precision
 | 
31.2%
 | 
30.8%

Approximate confirmed models
 | 
266
 | 
701

The implied reduction is approximately 62%, consistent with the manuscript.

However, this does not necessarily establish that choosing Bambu on the basis of the reference-match metric is an inferior decision. A user may reasonably prefer a smaller, conservative catalogue, depending on the downstream application and the cost of unsupported predictions.

The result shows that benchmark-based selection can produce a different yield of confirmed models. It does not yet show that the reference-match metric rewards incorrect molecular pairings or that the higher-yield tool is preferable at a comparable operating point.

There are additional methodological questions. The precise reference-match metric is not defined, the highest-recovery tool is not named, and the independence of the reads used for molecular confirmation from the reads used to generate each submission is unclear.

Selecting the highest-recovery tool on the evaluation dataset also introduces a best-of-eleven selection effect.

Required revision: Report all eleven tools, their reference-match scores, output volumes, linkage precision and numbers of jointly supported models.

Where feasible, compare tools at matched output volume or matched linkage precision. If confidence scores are available, construct yield-versus-precision curves.

Distinguish unique transcript structures from redundant reported models, and use consistent numerator and denominator definitions.

Clarify whether the supporting molecules were independently generated or were among the reads used by the original tools.

The strongest version of this analysis would evaluate a tool-selection criterion on one dataset and test its resulting performance on another existing dataset. If that is not feasible, the comparison should be explicitly described as retrospective.

Dependency on unavailable material: Supplementary Fig. S4 and Table S3 are indispensable for assessing this analysis. My present concern is about the interpretation supported by the main text, not a definitive judgment that the underlying comparison is incorrect.

Major concern 13. Reproducibility and uncertainty estimation need further documentation

Location: [M1-1]–[M6-1].

Classification: (A)

The Methods provide a useful outline of the analysis but do not yet contain enough information to reproduce several central results independently.

Missing or insufficiently specified details include feature transformations, missing-value handling, exact training sample counts, class imbalance, conditional likelihood implementation, software versions, transcript clustering details, and preprocessing compatibility between CAGE datasets.

The bootstrap design also requires more explanation. Although 1-Mb genomic block resampling is preferable to treating every candidate as independent, the manuscript does not state how blocks are assigned to start groups and overlapping units, how one-to-one truth matching is handled in resampled datasets, or how many genomic blocks actually contribute eligible groups.

The confidence intervals appear to describe uncertainty conditional on the fitted models. They do not necessarily account for variability arising from model training or chromosome partitioning.

Required revision: Release the analysis code, processed candidate and label tables, chromosome partitions, model coefficients, fitted preprocessing parameters and scripts for reproducing each table and figure.

Report the number of contributing blocks, and assess sensitivity to reasonable alternative block sizes. For the main reversal result, a chromosome-level sensitivity analysis would be useful to determine whether one or two chromosomes dominate the effect.

The authors need not claim that every source of uncertainty has been incorporated, but they should specify which sources their confidence intervals represent.

Dependency on unavailable material: Some reproducibility information may be contained in supplementary files or a code availability statement not supplied for review.

4. Minor concerns
1. Distinguish locus support from transcript support

Location: [A], [R1-1], [D1].

Classification: (W)

The terms “real,” “spurious” and “transcribed unit” imply stronger biological labels than the reciprocal-overlap procedure establishes.

A candidate can match a truth locus without corresponding to a real transcript, which is precisely the manuscript's central argument.

Fix: Consistently use “locus-supported candidate,” “unsupported candidate” and “molecule-supported pairing” where appropriate.

2. Clarify the definition of a truth locus

Location: [M2-1], [M2-2].

Classification: (W)

It is unclear whether reciprocal overlap is calculated against the genomic envelope of a clustered locus or the union of its exonic intervals. These definitions can behave very differently for long, spliced transcripts.

Fix: Specify the exact interval representation and how chained exon-overlap clusters are handled.

3. Document chromosome exclusions

Location: [M2-1].

Classification: (W)

Fourteen training chromosomes and five test chromosomes are described, but the remaining chromosomes are not accounted for.

Fix: List all chromosomes by partition and explain exclusions, including sex chromosomes and mitochondrial sequence, if relevant.

4. Define the random baseline explicitly

Location: [R2-2], [R3-2], [M4-1], Table 1.

Classification: (W)

The expected random accuracy presumably equals the average fraction of supported candidates within each eligible group.

Fix: Provide the equation

𝐴
r
a
n
d
o
m
=
1
𝐺
∑
𝑔
=
1
𝐺
𝑠
𝑔
𝑚
𝑔
,
A
random
	​

=
G
1
	​

g=1
∑
G
	​

m
g
	​

s
g
	​

	​

,

where 
𝑠
𝑔
s
g
	​

 is the number of supported ends and 
𝑚
𝑔
m
g
	​

 is the number of ranked candidates. Specify the treatment of single-read-supported ends.

5. Endpoint matching may assign a single read to multiple candidates

Location: [M4-1], [M4-2].

Classification: (A)

The principal ±100-nt matching procedure could allow a molecule to support multiple closely spaced candidate ends or starts. The nearest-end restriction appears only in the stricter filtering analysis.

Fix: Quantify the frequency of multiple assignment and provide the main comparison with unique nearest-end and, where appropriate, nearest-start assignment.

6. Explain feature normalization across CAGE platforms

Location: [R1-3], [M3-1].

Classification: (W)

The H1 tag-based features are normalized to counts per million. It is not stated whether the original WTC11 features used the same transformation.

Fix: Report the exact normalization, transformation and fitted scaling parameters applied to both datasets.

7. Clarify the five-feature model definitions

Location: [R2-2], [M4-1], [M4-2], Table 1.

Classification: (W)

The five-feature models in WTC11 and K562 do not have identical feature sets. The former includes supporting replicates, whereas the latter includes distance rank.

Fix: Explicitly identify these as assay-specific five-feature models rather than implying that they are identical implementations.

8. Report the non-coding classification more carefully

Location: [R3-2], [M2-1], [M4-1].

Classification: (W)

Absence of overlap with a same-strand protein-coding gene does not necessarily establish that a candidate represents an lncRNA.

Fix: Distinguish annotated lncRNA loci from operationally defined non-coding candidate groups throughout the manuscript.

9. Provide counts for H1 and K562

Location: [R3-1], [R3-2], Table 1.

Classification: (W)

Percentages are given without corresponding counts of correctly ranked groups.

Fix: Include integer success counts, mean candidate counts, mean numbers of supported ends and total numbers of initially available groups.

10. Separate coding-only and non-coding results in K562

Location: [R3-3], Table 1.

Classification: (A)

The coding-inclusive result is dominated numerically by the much larger population of groups not present in the non-coding analysis.

Fix: Report coding-only results and explain whether removing the coding-overlap restriction changes the candidate sets of groups already present in the non-coding analysis. Do not infer coding-only performance by subtraction unless the populations and predictions are genuinely nested.

11. Explain the definition of “end strength”

Location: [R2-2], [M3-1], [M4-1], [M4-2].

Classification: (W)

It is unclear whether end strength means summed raw counts, normalized counts, replicate-averaged signal or another quantity.

Fix: Define this explicitly for QuantSeq and 3′T-fill, including handling of replicate variation and ties.

12. Specify the long-read assembler settings

Location: [R1-2].

Classification: (W)

The IsoQuant and StringTie2 comparisons lack information on software parameters, annotation guidance and filtering.

Fix: Provide commands or configuration files, and clarify whether these methods were evaluated under the same locus truth definition and exclusion criteria.

13. Report coordinates and identifiers for the illustrative loci

Location: [R4-3], Fig. 4c,d.

Classification: (W)

Chromosome numbers and endpoint distances are insufficient for independent inspection.

Fix: Provide genomic coordinates, strand, candidate scores, linked-read counts and associated gene identifiers where available.

14. Improve the transparency of post hoc analyses

Location: [M6-1], Table 1 note.

Classification: (W)

The Table 1 footnote is good scientific practice, but the distinction between prespecified and exploratory comparisons should be visible in the Results as well.

Fix: Explicitly label the relevant WTC11 comparison and any subsequent model or threshold analyses as exploratory.

15. Provide complete references

Location: References.

Classification: (W)

The supplied reference list contains abbreviated bibliographic entries.

Fix: Ensure complete titles, author information, publication details and persistent identifiers in the submission version. I have not independently verified the cited publications.

5. Internal numerical and logical inconsistencies

The central numerical results are largely internally consistent. I do not find evidence of a major arithmetic error in the principal WTC11 or molecular pairing results. There are, however, several definite or potential inconsistencies in wording, scope and methodological reporting.

5.1. One locus-level model or two?

Place 1 — [R3-1]:

“as the locus-level model, the frozen WTC11-trained model of the transfer analysis”

Place 2 — [D4]:

“Two locus-level models were tested, in two stem-cell lines”

These statements appear inconsistent. If H1 uses the unchanged WTC11-trained model, there is one fitted locus-level model evaluated in two cell lines, not two independently fitted models.

The Abstract similarly refers to “the locus-level models,” whereas [D1] refers to “the same model.”

Assessment: Apparent substantive reporting inconsistency.

Correction: State that one fitted locus-level model was evaluated in two cell lines, unless an additional independently trained model actually exists.

This distinction matters for judging generalizability.

5.2. The locus-level truth replicates were not used anywhere else

Place 1 — [R1-1]:

“two independent PacBio replicates that were not used anywhere else”

Place 2 — [R2-3]:

“Of 1,723 candidate ends whose unit matched a truth locus”

The truth loci derived from those replicates are clearly reused in the cross-classification analysis in [R2-3].

This may simply reflect an intended distinction between reuse of raw sequencing reads and reuse of derived truth labels. Nevertheless, the wording is too broad.

Assessment: Wording inconsistency, not evidence of data leakage.

Correction: State that the two replicates were used to construct locus-level truth labels and were not used to generate the WTC11 molecular pairing labels.

5.3. The H1 precision difference

Place 1 — [R1-3]:

“it raised precision from 0.149 for the evidence rule to 0.327”

Place 2 — [R1-3]:

“difference +0.177”

The difference between the displayed values is

0.327
−
0.149
=
0.178.
0.327−0.149=0.178.

Assessment: Minor numerical discrepancy, entirely compatible with rounding of the underlying unrounded values.

Correction: Verify the difference against the original counts and use consistent reporting precision. No substantive concern if explained by rounding.

5.4. Replication in an independent molecular assay

Place 1 — Results section heading:

“The pattern replicates in a second cell line and in an independent single-molecule assay”

Place 2 — Table 1, K562:

“K562 (TIF-Seq2): 260; 0.476; 0.762; 0.796; —; +0.035 (−0.026, +0.091); —”

The absence of a locus-level model in K562 means that the principal performance reversal is not evaluated using TIF-Seq2.

What replicates across assays is the strong performance of the strongest-end baseline and the relatively modest observed increment of the tested within-start model.

Assessment: Logical inconsistency in the scope of the replication claim.

Correction: Rename the section to distinguish H1 replication of the reversal from K562 cross-assay validation of the pairing baseline.

5.5. The maximum reported improvement from within-start learning

Place 1 — [A]:

“models trained within start groups added observed improvements of 0–3.5 points”

Place 2 — [R3-3]:

“With coding loci included (4,781 groups), the within-start model improved on the rule by 5.5 points”

The Abstract's range is correct for the principal non-coding analyses, but it is not correct as a summary of every reported analysis.

Assessment: Scope ambiguity, rather than arithmetic error.

Correction: Add “in non-coding start groups” to the Abstract and consider explicitly mentioning the 5.5-point improvement in the coding-inclusive analysis.

5.6. Claims of limited improvement versus inconclusive confidence intervals

Place 1 — [I4]:

“learned within-start models add little”

Place 2 — [R3-1]:

“the confidence interval (−7.2 to +7.2 points) did not exclude an improvement larger than the prespecified margin of five points”

Place 3 — [R3-2]:

“an observed improvement of 3.5 points (95% CI −2.6 to +9.1) that neither excludes a gain above five points nor establishes one”

The Results correctly distinguish observed differences from inferential conclusions, but the Introduction makes a stronger general statement.

Assessment: Interpretive inconsistency.

Correction: Use “the tested within-start models provided small observed improvements, although larger improvements could not be excluded in H1 and K562.”

5.7. Construction of the SIRV decoys

Place 1 — [R4-1]:

“combining the start of one isoform, the intron chain of a second and the end of a third”

Place 2 — [M5-1]:

“the start, intron chain and end of annotated isoforms not all from the same isoform”

The first wording suggests three different donor isoforms. The second permits two donors, with two components taken from the same isoform.

These construction procedures can generate different decoy sets.

Assessment: Methodological ambiguity requiring clarification.

Correction: State whether two-donor and three-donor combinations are both permitted, and describe the enumeration and deduplication procedure.

5.8. Both endpoints within 200 nt versus the joint-support matching window

Place 1 — [R4-1]:

“Most of these 80 were near-copies of the isoform that donated the intron chain, with both ends within 200 nt of its ends.”

Place 2 — [M5-1]:

“jointly supported if one read had its exact intron chain with both ends within 50 nt.”

These statements are not mathematically contradictory. However, the 200-nt observation does not directly explain joint support under the 50-nt criterion.

Assessment: Incomplete explanatory connection.

Correction: Report how many of the 80 jointly supported decoys have both endpoints within the actual 50-nt matching tolerance of a genuine SIRV isoform.

5.9. Full-length long-read methods remained better

Place 1 — [R1-2]:

“Full-length long reads remained better”

Place 2 — [R1-2]:

“StringTie2 [19] 0.476 at 0.420.”

The locus-level model has precision 0.488 and recall 0.330. StringTie2 has slightly lower precision and higher recall.

IsoQuant clearly achieves higher reported values for both metrics, but StringTie2 does not dominate the locus-level model on both measures.

Assessment: Imprecise comparative interpretation.

Correction: Describe IsoQuant as outperforming the model on both reported metrics and StringTie2 as achieving higher recall at similar precision.

5.10. Same confirmation fraction versus statistical equivalence

Place 1 — [R4-2]:

“The two tools confirmed the same fraction of their models”

Place 2 — [R4-2]:

“0.312 and 0.308; difference −0.004, 95% CI −0.056 to 0.047”

The observed fractions are similar, not identical. The confidence interval is compatible with non-negligible differences in either direction. No equivalence criterion is stated.

Assessment: Overinterpretation of a small observed difference.

Correction: Use “similar observed confirmation fractions” rather than “the same fraction.”

Numerical cross-checks that pass

The following values can be independently reconstructed from the manuscript and figure legends.

Reported quantity
 | 
Recalculation
 | 
Assessment

Model decided precision, 0.488
 | 
103/211 = 0.4882
 | 
Correct

Evidence rule precision, 0.182
 | 
93/511 = 0.1820
 | 
Correct

Model recall, 0.330
 | 
103/312 = 0.3301
 | 
Correct

Evidence rule recall, 0.298
 | 
93/312 = 0.2981
 | 
Correct

Average candidates per WTC11 group, 14.0
 | 
3,655/261 = 14.004
 | 
Correct

Average supported ends per group, 3.1
 | 
805/261 = 3.084
 | 
Correct

Locus-matching candidates with molecular support, 26%
 | 
441/1,723 = 25.59%
 | 
Correct

Molecularly supported candidates without locus match, 45%
 | 
364/805 = 45.22%
 | 
Correct

Jointly supported SIRV decoys, 5.8%
 | 
80/1,386 = 5.77%
 | 
Correct

K562 strongest end above chance, 28.6 points
 | 
76.2 − 47.6 = 28.6
 | 
Correct

Two further observations should not be treated as numerical errors:

The WTC11 random accuracy of 26.5% differs from the pooled supported fraction of 22.0% (805/3,655). This is entirely possible if random accuracy is calculated as the mean of group-specific supported fractions rather than the pooled candidate-level fraction.

Similarly, the K562 observed improvement of 3.5 points is compatible with the displayed accuracies of 76.2% and 79.6%, despite their displayed difference being 3.4 points. With 260 groups, 198 and 207 successes respectively would imply an unrounded difference of 3.46 points.

Overall, the numerical reporting appears careful. The more important weaknesses concern interpretation and evaluation design.

6. Overclaims and underclaims
6.1. Overclaims

Location
 | 
Current claim
 | 
Reviewer assessment

[A], [I3]
 | 
The transfer question has not been tested directly.
 | 
Potentially defensible, but the absolute novelty claim requires more precise positioning against previous computational studies.

[R1-1]
 | 
Separation of real from spurious lncRNA units.
 | 
The labels establish locus agreement or lack of observed transcript overlap, not molecular existence.

[R1-3]
 | 
The model learned something real and portable.
 | 
Portability of decided precision is shown; transfer at comparable recall and strict precision is not demonstrated in the main text.

[I4], [D2]
 | 
Learned models add little.
 | 
Supported as a description of observed increments for the tested models, not as a general limitation of machine learning.

[D1]
 | 
The model favours long, well-transcribed regions.
 | 
Plausible mechanistic explanation, but not systematically demonstrated.

[D2]
 | 
The strongest-end rule solves most supported cases.
 | 
It ranks one observed end first in most eligible groups; it does not solve the general endpoint reconstruction problem.

[D2]
 | 
Assigning ends beyond this requires molecular linkage.
 | 
The experiments do not establish a universal ceiling on prediction from unlinked evidence.

[I2], [D3]
 | 
Existing benchmarks do not capture molecular endpoint pairing.
 | 
Too categorical. Full-reference transcript matching can assess endpoint combinations indirectly, although it does not establish independent molecule-level validation.

[R4-2]
 | 
Reference-based tool selection leads to inferior molecular recovery.
 | 
Demonstrated for absolute confirmed-model yield, but not necessarily for matched precision, output volume or overall utility.

[D5]
 | 
Defining what a transcript unit is requires linked evidence.
 | 
Appropriate for direct molecular verification, but too strong if interpreted as ruling out accurate probabilistic inference without linked reads.

The most problematic conceptual overclaim is the suggestion that the small observed improvement over the strongest-end baseline establishes a fundamental information limit.

There is an important distinction between non-identifiability and predictability. Separate endpoint measurements do not, in general, uniquely identify the joint distribution of starts and ends. However, genomic constraints, sequence information, expression patterns and learned biological priors can still provide predictive information about likely pairings.

The manuscript does not need to prove a fundamental limitation. Its empirical result concerning the divergence between annotation objectives is sufficiently interesting on its own.

6.2. Underclaims

Several aspects of the manuscript are potentially more important than the authors currently emphasize.

1. The performance reversal is stronger than a failure to transfer.

Locus-level model versus strongest-end rule

WTC11

−9.6 percentage points

Strongest end

70.5%

Locus-level model

60.9%

H1

−17.0 percentage points

Strongest end

85.0%

Locus-level model

68.0%

Paired difference, 95% CI: WTC11, −16.5 to −4.0 points; H1, −27.2 to −7.3 points.

The differences are substantial, replicated across the two cell lines and have confidence intervals excluding zero. This is the strongest result of the manuscript.

The authors should emphasize the demonstrated negative transfer between these particular objectives rather than concentrating excessively on the proposition that learning adds little.

2. The locus-level improvement survives the stricter denominator.

Although the manuscript's headline precision excludes undecided units, strict precision increases from 7.1% to 15.7%. The model halves output volume while increasing the number of supported predictions from 93 to 103.

This is an important positive result and deserves to be reported directly.

3. The candidate cross-classification provides direct evidence of label mismatch.

The observation that approximately 74% of locus-matching candidates do not meet the molecular support criterion, together with the observation that approximately 45% of molecule-supported candidates fail to match the locus truth, is central to understanding the optimization problem.

This analysis could be developed into a more systematic investigation of relationships between annotation labels.

4. The strongest-end baseline is practically valuable independently of the negative learning result.

A training-free baseline achieving 70.5–85.0% conditional Top-1 accuracy across three cell lines and two molecular assays is useful for future computational studies.

The baseline deserves presentation as a reproducible reference method in its own right, with its limitations and conditions of applicability clearly specified.

5. The coding-inclusive K562 analysis is a positive learning result, not merely an exception.

The improvement of 5.5 percentage points, with a confidence interval of 3.0–7.8 points, suggests that combinations of geometry and end signal can provide meaningful predictive information.

Relative to the strongest-end error rate of 18.3%, the observed 5.5-point improvement represents approximately a 30% reduction in Top-1 errors.

Characterizing this improvement as simply “small” risks understating its practical significance.

This result may provide an important opportunity to explain when genomic context becomes useful for endpoint prediction.

6. The manuscript could make a broader methodological contribution through benchmark design.

The proposed separation between locus-level support and molecular linkage could be formalized as a reusable benchmarking framework.

Rather than simply recommending that the two quantities be reported separately, the authors could define a common evaluation protocol, candidate-generation procedure, eligibility criteria, baseline and set of complementary metrics.

Such a contribution would strengthen the suitability of the manuscript for Bioinformatics considerably.

7. Priorities for revision and final recommendation

The concerns are not all of equal importance. I would distinguish the revisions necessary to establish the central result from extensions that would increase its generality.

Revision
 | 
Bioinformatics
 | 
BMC Bioinformatics

Controlled comparison of training objectives
 | 
Essential
 | 
Essential, potentially simplified

Strict precision and undecided predictions
 | 
Essential
 | 
Essential

Matched locus-level comparisons
 | 
Essential
 | 
Essential

Eligibility and molecular label sensitivity
 | 
Essential
 | 
Essential

Additional ranking metrics
 | 
Essential
 | 
Strongly desirable

Alternative model family
 | 
Essential
 | 
Desirable, or narrow the claims

Mechanistic analysis of the reversal
 | 
Essential
 | 
Strongly desirable

Validation independence documentation
 | 
Essential
 | 
Essential

SIRV decoy validation
 | 
Essential
 | 
Essential

LRGASP comparison at comparable operating points
 | 
Essential if retained as a major claim
 | 
Essential or substantially reframe

Additional experimental datasets
 | 
Desirable but not essential
 | 
Not essential

Are new experimental data necessary?

Classification: (E) — Optional extension.

Additional linked-end measurements in more heterogeneous tissues, less closely related cell types, or an independently generated end-pairing dataset would strengthen the generalizability of the findings.

However, I would not insist on new wet-laboratory experiments to support the manuscript's central, appropriately restricted claim. Most of the important weaknesses can be addressed through reanalysis of existing data.

If the authors wish to retain substantially broader claims about the general limits of learning from unlinked endpoint evidence across human transcriptomes, additional experimental validation would become more important.

Suggested central conclusion

A conclusion more closely aligned with the evidence currently presented would be:

Models optimized for locus-level transcript support need not improve molecular endpoint pairing. In two human stem-cell lines, a locus-level model that improved locus discrimination ranked molecule-supported ends less accurately than a training-free strongest-end baseline. Across three cell lines and two molecular assays, this baseline performed well in eligible non-coding start groups, while the tested within-start models yielded small observed improvements, with uncertainty remaining about their potential benefit in some datasets. These findings motivate separate evaluation of locus detection and molecular endpoint linkage.

Final recommendations

Bioinformatics (Original Paper): Major revision.

The manuscript has the potential to make a useful methodological contribution, but the current analysis does not yet sufficiently isolate the cause of the objective mismatch or demonstrate its broader consequences for computational annotation. A revision limited to textual clarification would not be sufficient. Additional controlled analyses and a more systematic benchmarking contribution are necessary.

BMC Bioinformatics: Major revision.

The manuscript has a clear and potentially publishable empirical contribution. The principal findings are sufficiently interesting for this journal, provided that the evaluation population, incomplete molecular labels, precision definitions, validation design and generalizability of the conclusions are addressed rigorously. A narrower, well-supported empirical paper would be acceptable without introducing a substantially novel algorithm.

Final reviewer assessment: This is a promising manuscript with a meaningful and reasonably convincing central observation. Its principal weakness is not numerical correctness, but the tendency to generalize beyond what a selected evaluation population and a limited set of computational models can establish. I would be supportive of publication following substantial revision, particularly if the authors strengthen the investigation of why locus-level optimization impairs molecular pairing rather than attempting to establish a general ceiling on the usefulness of unlinked endpoint evidence.

These recommendations remain conditional on inspection of the unavailable figure images and supplementary materials, particularly Supplementary Table S1, the eligibility analyses, the robustness analyses, and the full LRGASP comparison.

