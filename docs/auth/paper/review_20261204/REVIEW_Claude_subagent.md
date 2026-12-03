<!-- 第三方模拟审稿：Claude Opus 子代理（思考强度 medium），只给正文 PDF（manuscript_main.pdf，sha256 294d7603…），不读其他文件、不联网。2026-12-04。下面是原文。 -->

# Referee report

**Manuscript:** "Locus-level transcript detection does not guarantee accurate molecular endpoint pairing"

**Basis of review:** the 9-page main PDF only (text, Figs. 1–4, Table 1, Methods, references). The supplement (Supplementary Figs. S1–S4, Tables S1, S3, S4), the code and the data links are not provided. All are placeholders. I flag below each claim that depends on them.

---

## 1. Summary of claims

The authors train an 18-feature L2-logistic-regression model on unlinked CAGE starts and QuantSeq 3′ ends in WTC11 to separate long-read-supported from unsupported lncRNA "units". On five held-out chromosomes it raises precision among decided units from 0.182 (an evidence rule) to 0.488 at similar recall, and a frozen copy improves precision in H1 (0.149 to 0.327).

They then define a within-start pairing task: rank the candidate ends of each CAGE start and score whether the top end is linked to the start by at least two single molecules (PacBio reads in WTC11 and H1, TIF-Seq2 in K562). On this task a zero-training "strongest 3′ end" rule scores 70.5–85.0% Top-1. Within-start learned models add 0–3.5 points (5.5 points in K562 when coding loci are included). The locus-level model is 9.6 and 17.0 points worse than the rule in WTC11 and H1.

A SIRV endpoint-swap decoy analysis and a re-analysis of LRGASP submissions are offered as further evidence. The authors conclude that locus-level and molecule-level accuracy should be benchmarked separately, with the strongest-end rule as the baseline for the latter.

## 2. Overall assessment

**Novelty: low to moderate.** The authors state the conceptual point themselves in [I3]: "It is therefore known that separately measured ends cannot, in general, define transcript units." What is new is an empirical demonstration that one particular locus-level classifier is worse than a trivial rule at within-start end choice. That model is a linear model trained with labels that ignore exact end positions (reciprocal overlap ≥0.5 with a locus), and it was never trained to rank ends within a start. Its failure on that task is close to expected by construction. The benchmark recommendation (report pairing separately; use a strongest-end baseline) is sensible but modest.

**Significance: limited in its current form.**
- The general title and conclusion rest on one locus-level model, evaluated in two stem-cell lines.
- The model's deficit is measured only with PacBio cDNA labels, an assay whose length and 5′-truncation biases work specifically against the long-span ends the locus model prefers.
- The eligible start groups are a small, highly expressed subset (261 of 3,856 in WTC11).

**Soundness: several unresolved threats.**
- Labels for "supported" ends are confounded with expression. Both the evidence and the labels are oligo-dT-primed in WTC11 and H1.
- The locus-level "truth" definition itself appears to mislabel the correct short units (Fig. 4c,d).
- The headline "divergence" between the two kinds of correctness relies on a non-significant locus-level advantage (+6.5 points, CI −1.8 to +15.9).
- The independence of replicates in H1 is unclear.
- Some confidence intervals in the figures look implausibly wide.

Statistical reporting (block bootstrap, a prespecified margin, post hoc comparisons marked) is above average. However, the prespecification cannot be verified without Table S1 and a timestamped protocol.

**Recommendations:**
- **Bioinformatics (Original Paper):** reject in the current form. There is no method or tool contribution, the generality claim is supported by a single weak model, and the central comparison has unaddressed label-bias confounds. It could be reconsidered as a substantially expanded benchmark (several locus-level methods, including published end-guided assemblers, and bias-controlled labels).
- **BMC Bioinformatics:** major revision.

## 3. Major concerns

**M1. The locus-level model is a strawman for the pairing task, and the title generalises from one model.**
- **Where:** [R2-2], [R3-1], [D1], [D4], Title, Abstract.
- **Problem:** The locus-level model is trained on supported vs unsupported units, where "supported" means reciprocal overlap ≥0.5 with a lncRNA locus ([M2-2]). Several ends of the same start can therefore all be "supported". Undecided units are excluded from training, and the model is never trained to discriminate among ends of one start. A model trained this way is not expected to rank ends within a start well. The finding that it does worse than the strongest-end rule therefore shows little about "locus-level transcript detection" in general.
- **Inconsistency:** [D4] states "Two locus-level models were tested". [R3-1] says H1 used "the frozen WTC11-trained model". That is one model evaluated twice.
- **Why it matters:** The title and abstract make a general statement. The evidence covers one L2 logistic regression with q = 0.53 and greedy non-overlap selection.
- **Fix:**
  - (A) Evaluate several locus-level methods on the same pairing task. Candidates: end-guided assembly from short reads plus CAGE and polyA (e.g. Bookend [8]); StringTie2 or IsoQuant ends restricted to the evidence; a non-linear locus classifier (gradient boosting); and a locus model trained with an end-sensitive label (stricter reciprocal overlap, or matching of both ends).
  - (W) Otherwise retitle and reword to "a locus-level classifier trained on …" and fix the "two models" statement.

**M2. Molecule "support" labels are confounded with end expression, which advantages the strongest-end rule.**
- **Where:** [R2-1], [M4-1].
- **Problem:** An end is "supported" if ≥2 full-length reads link it to the start and "competing" if 0 do. At fixed sequencing depth, a truly used but weakly expressed end often has 0–1 reads, so it is labelled competing or dropped. The same polyadenylation-site usage drives both the QuantSeq signal (the rule's input) and the read counts (the label). Part of the rule's 70–85% Top-1 is therefore expected from depth alone, whatever the pairing biology. The same mechanism penalises any method that picks a genuine but minor end.
- **Fix:**
  - (A) Report Top-1 as a function of linking-read depth (downsample the labelling reads; stratify by start coverage).
  - (A) Use a relative label, e.g. "the end carrying the most linking reads" or a fraction of linking reads, and test whether the rule's lead persists.
  - (A) Report how often the rule's chosen end is supported while a locus-model end with 1 read is ignored.
  - (A) Report results in "hard" groups where the strongest end is linked predominantly to a different start. That is the biologically interesting pairing case (cf. ref. 16), and the strongest-end rule should fail there by design.

**M3. Shared oligo-dT and internal-priming artefacts between evidence and labels (WTC11 and H1).**
- **Where:** [M1-1], [M4-1], [R2-3].
- **Problem:** QuantSeq ends and PacBio cDNA 3′ ends are both oligo-dT-primed. Internal priming at A-rich sites, and 3′ biases generally, produce correlated artefacts in the rule's input and in the labels. The "stricter read filters" filter reads by a TALON internal-priming fraction but leave the QuantSeq sites unfiltered. They also cut the evaluable set to 100 groups.
- **Fix:**
  - (A) Filter QuantSeq sites for internal priming (A-run and PAS criteria) and recompute.
  - (A) Report Top-1 restricted to ends with a canonical PAS.
  - (A) Note that K562 (3′T-fill) avoids this, but has no locus-model comparison there (see M4).

**M4. The locus-model deficit is never tested outside PacBio cDNA, the assay most biased against the long-span ends that model prefers.**
- **Where:** [R3-2], Fig. 3a ("n/a"), [D4].
- **Problem:** [R3-2] acknowledges that PacBio cDNA truncates at the 5′ end and favours shorter molecules. Requiring a read's 5′ end within 100 nt of the CAGE start further selects complete, short molecules. The ties-to-nearer-end rule and short-molecule bias both reward proximal ends. The case in Fig. 4c is exactly this (5.5 kb vs 43.5 kb). The independent assay (TIF-Seq2) is used only for the rule-vs-learned comparison, so the paper's main negative result is never replicated in an assay without this bias.
- **Fix:**
  - (A) Apply the frozen WTC11 model to K562, as was done for H1 with FANTOM5 DPI starts. Map 3′T-fill sites to the end features (supporting replicates, signal, A content, PAS, rank), which appear computable.
  - (A) Stratify all Top-1 results by span length or distance rank of the chosen end, and show the length distribution of ends chosen by each method versus supported ends.
  - (A) Use other WTC11 LRGASP long-read data (CapTrap-PacBio, ONT, R2C2) as alternative molecule labels.

**M5. The locus-level truth definition appears to mislabel correct units, so the "divergence" may partly be a label artefact.**
- **Where:** [R2-3], Fig. 2c, Fig. 4c,d, [M2-1]–[M2-2].
- **Problem:** In Fig. 4c the only molecule-linked end (107 linking reads, strongest signal) is drawn in grey, i.e. its unit does *not* match a truth locus. The end the locus model chose (no linking molecules) is yellow (matches). The same holds in Fig. 4d. Truth loci are clusters of TALON transcripts merged "by exon overlap on the same strand", and matching requires reciprocal overlap ≥0.5. A long merged locus will therefore fail to match the genuine short unit. Fig. 2c's 364 molecule-supported ends "not matching a truth locus" (45%) may largely be this effect. If so, the paper is partly measuring the coarseness of its own locus label rather than a general property of locus-level detection.
- **Fix:**
  - (A) Recompute Fig. 2c/2d and the locus-level results with transcript-level matching (each truth transcript separately, or matching of both ends within a tolerance), without exon-overlap clustering.
  - (A) Report how many of the 364 cases are explained by a longer merged locus.
  - (W) Discuss this explicitly.

**M6. The claimed divergence in Fig. 2d rests on a non-significant locus-level advantage.**
- **Where:** [R2-3], Fig. 2d.
- **Problem:** On the 261 groups, the locus model's top end matches a truth locus only about 56.5% of the time, and 50% for the five-feature model: +6.5 points, 95% CI −1.8 to +15.9. The text calls this "somewhat more often" and builds the narrative "the two kinds of correctness diverged on the same candidates" on it. Within the pairing set, the locus model is therefore not demonstrably better by the locus criterion. It is only demonstrably worse by the molecule criterion.
- **Fix:**
  - (W) State this plainly.
  - (A) Show the trade-off over the full candidate set, or across the operating range, not just the Top-1 end.

**M7. Precision "among decided units" hides most predictions; strict precision is defined but never reported.**
- **Where:** [R1-2], Fig. 1b,c, [M3-2].
- **Problem:** Fig. 1c shows about 660 learned-model predictions, of which only 211 are decided (103 supported, 108 unsupported). Roughly two-thirds are "undecided", i.e. they overlap an observed transcript without matching a lncRNA locus. Strict precision is about 103/660 ≈ 0.16, against about 93/1,320 ≈ 0.07 for the evidence rule. The model's main effect may be to move predictions into transcribed regions (consistent with [D1]). That is detection of transcription, not of correct lncRNA units. The IsoQuant/StringTie2 comparison needs the same accounting.
- **Fix:**
  - (A) Report strict precision, the undecided fraction and the composition of undecided units (coding-overlapping, partial lncRNA overlap, antisense) for every method, including IsoQuant and StringTie2.
  - (W) Temper "well suited to finding and ranking transcribed units" in [D2].

**M8. Replicate independence and test-set leakage in H1.**
- **Where:** [R1-1], [R3-1], [M2-1], [M4-1].
- **Replicates:** [R1-1] claims the truth replicates "were not used anywhere else". For H1, [M4-1] says molecule labels came from "replicates 1 and 3 pooled", but the replicates used for H1 truth loci are never named. If replicate 3 serves both, truth and labels are not independent.
- **Chromosomes:** The H1 test set adds chr9, 12, 13 and 20. These appear to be among the 14 WTC11 training chromosomes on which the frozen model was trained (14 + 5 = 19 chromosomes; the three unused autosomes, chrX and chrY are never identified). Many lncRNA loci are shared between iPSC and ESC, so this is leakage for the transfer claim.
- **Reuse:** [D4] acknowledges that the WTC11 test chromosomes were reused after the locus-level read-out.
- **Fix:**
  - (W) List exactly which replicates and chromosomes are used where.
  - (A) Rerun H1 transfer and pairing on WTC11-held-out chromosomes only. Use non-overlapping replicates for truth and labels, or show that results are unchanged.

**M9. "Learned models add little" may reflect weak learners and small training sets, and the abstract omits the one significant gain.**
- **Where:** Abstract, [R2-2], [R3-2]–[R3-3], [D2], Table 1.
- **Problem:** The within-start learners are linear conditional logits with 5 or 18 hand features. Training-group counts are not reported in the main text (only in Table S4, which is not provided). The one setting with more data (K562 including coding loci, 4,781 groups) gives a significant +5.5 points (CI 3.0–7.8), which exceeds the authors' own 5-point margin. The abstract reports "0–3.5 points" and omits it.
- **Fix:**
  - (A) Give training sizes and learning curves.
  - (A) Try a non-linear learner (e.g. gradient boosting) with additional features: PAS motif strength, distance to the next CAGE start, conservation, competing-start density.
  - (A) Train on coding-plus-lncRNA groups and evaluate on the lncRNA subset.
  - (W) Report the 5.5-point gain in the abstract.

**M10. The eligible subset is small and selected, which limits any recommendation for annotation practice.**
- **Where:** [R2-1], [D4].
- **Problem:** Only 261 of 3,856 WTC11 start groups (6.8%) are eligible. Eligibility requires ≥10 reads starting at the start, so the groups are highly expressed, which is where a strongest-end heuristic is most likely to work. Yet [D2] recommends the rule for lncRNA annotation from cheap evidence, which typically concerns low-expression loci.
- **Fix:**
  - (A) Report results by coverage stratum in the main text (currently only in Supplementary Figs. S2–S3, not provided).
  - (A) Estimate performance with a relaxed coverage threshold.
  - (W) Restrict the scope of the recommendation.

**M11. The LRGASP analysis does not support the conclusion drawn from it.**
- **Where:** [R4-2].
- **Problem:** The two tools have the same linkage precision (0.312 vs 0.308; difference −0.004, CI −0.056 to 0.047). The 62% gap in confirmed models comes entirely from output volume (853 vs 2,276 models). That is a sensitivity difference, not evidence that the reference-match metric misjudges pairing quality. The second tool is not named in the main text. "Protein-coding loci behaved the same way" has no numbers. It is also not stated whether "molecule confirmation" uses the same WTC11 PacBio reads the submissions were built from, which would be circular.
- **Fix:**
  - (W) Name the tool and give coding numbers.
  - (A) State the read source for confirmation, and use reads not given to submitters, or another platform.
  - (A) Show a metric ranking that actually changes when pairing is scored.
  - (W) Otherwise drop the claim that "this matters for how tools are chosen".

**M12. The SIRV decoy result is partly true by construction, and the claim that existing metrics miss it is overstated.**
- **Where:** [R4-1], Fig. 4b, [D3], [M5-1].
- **Construction:** "Assessable" requires ≥3 reads at the start and ≥3 at the end. 5′- and 3′-end support are therefore 1.00 by definition for every assessable item (Fig. 4b), and only junction support carries information.
- **Near-copies:** Decoys include near-copies of true isoforms; "most of the 80" jointly supported decoys had both ends within 200 nt of the chain donor. These should be deduplicated against true isoforms before computing 5.8%.
- **Existing metrics:** "Joint support" (one read with the exact intron chain and both ends) is essentially full-length read support. SQANTI-style FSM classification and per-read metrics (ref. 11) already approximate it, so "a complementary dimension that existing scores do not capture" ([D3]) overstates the gap.
- **Fix:**
  - (A) Deduplicate near-identical decoys.
  - (W) Report junction support only.
  - (W) Position the result relative to FSM/full-read support.

**M13. Prespecification cannot be verified.**
- **Where:** [M6-1], Table 1 footnote, [R3-1].
- **Problem:** Prespecified decision rules, the 5-point margin and the deviations are all in Table S1, which is not provided. The WTC11 strongest-end comparison is post hoc.
- **Fix:** (W) Provide a timestamped protocol (OSF, a Zenodo snapshot or a git tag) and summarise the prespecified hypotheses and their verdicts in the main text.

## 4. Minor concerns

1. **"Five-feature model" names three different feature sets:**
   - the locus-level "five signal/density" model (Fig. 1d);
   - the PacBio within-start model: end signal, supporting replicates, length, internal end sites, internal starts ([M4-1]);
   - the K562 within-start model: end signal, length, distance rank, internal end sites, internal starts ([M4-2]).

   Rename them or list each explicitly. (W)
2. **Contradictory K562 coding-included groups.** [M4-1] defines a group as "candidate ends with no same-strand coding overlap", yet K562 "coding loci included" (4,781 groups) exists. Describe how those groups were formed. (W)
3. **Ends with exactly one linking read.** They are neither supported nor competing. State whether they remain candidates, whether choosing one counts as failure, and how "random" (26.5%) is computed. Note that 3.1/14.0 = 22%, so it is presumably a mean of per-group ratios. (W)
4. **Evidence-rule baseline.** "Farthest of the three nearest ends" is an unusual baseline. Justify it, or add the nearest-end and strongest-end rules at the locus level. (W/A)
5. **H1 recall** is not reported in the main text. The transfer claim relies entirely on Supplementary Fig. S1. (W)
6. **Missing information:** class balances (supported, unsupported and undecided counts) for training, and how WTC11 CAGE clusters were formed (clustering distance). (W)
7. **Unsupported mechanism in [D1].** "The locus-level model favours units that overlap long, well-transcribed regions" is asserted without analysis. Show span-length distributions or feature weights. (A)
8. **Unreported feature-subset controls.** Fig. 1d omits span/overlap-only and coding/antisense-overlap features. These are the likeliest drivers of the "transcribed region" effect. (A)
9. **Multiple comparisons** across many Top-1 contrasts are not discussed. (W)
10. **Supplementary numbering.** S4 is cited before S1 and S3, and Table S2 is never cited. (W)
11. **Unsourced claim in [I1].** "these unlinked measurements are increasingly used to annotate transcripts where full-length reads are unavailable" needs citations. (W)
12. **References to verify:** ref. 12 (Nat Commun 2026 DOI), ref. 16 (Science 2025, "eado8279") and ref. 15 (bioRxiv 2023; check for a published version). (W)
13. **Terminology** ("unit", "transcript unit", "truth locus", "decided", "undecided", "molecule-supported", "linked") is used without a single formal definition. Add a definitions box. (W)
14. **Placeholders.** The code and data URLs are placeholders, and per-group predictions are needed for reproducibility. (W)
15. **StringTie vs StringTie2.** The text says "StringTie2" and Fig. 1b says "StringTie (long reads)". (W)

## 5. Figure-by-figure comments

**Fig. 1.**
- **(a)** The legend says "overlaps an observed transcript only" while the text and caption say "undecided". Use one term. The annotation text "candidate units: each start × its 20 nearest downstream ends…" overlaps the orange bar.
- **(b)** Supports [R1-2]; the numbers match (0.182/0.298, 0.300/0.295, 0.488/0.330). Strict precision should be added (M7). It is not stated which predictions IsoQuant and StringTie2 count as "decided".
- **(c)** The counts are consistent with precision (93/511, 103/211). The panel letter "d" collides with the "composition of predictions" title. The plot shows that undecided units dominate, but the text never mentions this.
- **(d)** "Evidence rule" is not a feature-set control and should be visually separated. There are no CIs, and the subsets are not exhaustive (minor 8).

**Fig. 2.**
- **(a)** A clear schematic.
- **(b)** The 95% CI lines appear very wide and asymmetric around the bar ends; for "strongest end" the line appears to span roughly 0.5–0.9. That is much wider than a binomial interval for n = 261 (about ±0.055) and seems inconsistent with the narrow paired-difference CIs in Table 1. Please verify how these intervals are computed and drawn. The 0.26 label versus 26.5% in the text is a rounding issue.
- **(c)** The counts are internally consistent (441 + 1,282 + 364 + 1,568 = 3,655; 1,723 matching; 805 supported). The "<2" column mixes 0-read (competing) and 1-read ends; split it.
- **(d)** Consistent with the text. Mark the +0.065 difference as non-significant (M6).

**Fig. 3.**
- **(a)** The panel labels "a" and "b" collide with the legend ("locus-level modelb"). The caption does not say what the error bars are. As in Fig. 2b, the vertical bars on the strongest-end, within-start and locus columns appear much longer than expected for 153–261 groups and overlap the value labels. Please check. The WTC11 within-start bar is the 18-feature model (0.71); say so.
- **(b)** The H1 "strongest end − random" estimate has no visible CI while WTC11 and K562 have one. The ±5-point band helps. Consider adding K562 coding-included to the "strongest − random" block for completeness.

**Table 1.** Consistent with the text. The footnote ("the prespecified comparison, with the five-feature model, gives identical values") is confusing because the within-start column for WTC11 is the 18-feature model. Show both rows explicitly. A column with the number of training groups is needed.

**Fig. 4.**
- **(a)** A clear schematic.
- **(b)** 5′ and 3′ "support" equal 1.00 by construction for assessable items (M12). "Each part supported (all 1.00)" should say so. n = 59 should be described as 59 *assessable* isoforms.
- **(c,d)** The dual y-axes (log signal on the left, linking molecules on the right) with the dots overplotted on bars are hard to read. The "strongest end (5-feature model)" label overlaps the axis. Most importantly, in both panels the molecule-linked strongest end is grey, i.e. its unit does not match a truth locus. This is a substantive point the text does not address (M5). In (d) two adjacent candidates near 5.4–5.7 kb have similar signal and dots; mark which one is "the strongest".

## 6. Internal numerical and factual inconsistencies

1. **One model or two?** [D4]: "Two locus-level models were tested, in two stem-cell lines" vs [R3-1]: "as the locus-level model, the frozen WTC11-trained model of the transfer analysis".
2. **Within-start gains in the abstract vs Table 1.** Abstract: "models trained within start groups added observed improvements of 0–3.5 points" vs Table 1 / [R3-3]: K562 coding loci included, "+0.055 (+0.030, +0.078)".
3. **Replicate independence.** [R1-1]: truth replicates "were not used anywhere else" vs [M4-1]: H1 molecule labels "from replicates 1 and 3 pooled", while the H1 truth replicates are unspecified. Overlap is possible.
4. **Group definition.** [M4-1]: "candidate ends with no same-strand coding overlap formed a group" vs Table 1 / [R3-3]: "K562, coding loci included, 4,781 groups".
5. **"Five-feature" definitions.** [M4-1]: "end signal, supporting replicates, length, internal end sites and internal starts" vs [M4-2]: "end signal, length, distance rank, internal end sites and internal starts". Both are called the five-feature model.
6. **Transfer difference.** [R1-3]: "from 0.149 … to 0.327 (difference +0.177)", but 0.327 − 0.149 = 0.178. This is rounding, but give three-decimal inputs consistently.
7. **Chance level.** [R2-2] and Table 1: 26.5% / 0.265 vs Figs. 2b and 3a: 0.26. Under conventional rounding 0.265 becomes 0.27.
8. **"Competing" vs the Fig. 2c column.** [R2-1]: "competing if no read did" vs Fig. 2c: "<2 linking molecules" (2,850 ends). The column includes 1-read ends that are neither supported nor competing.
9. **SIRV isoform count.** [R4-1]: "against all 59 true isoforms" vs [M5-1], where assessability is a filter. 59 is the assessable count, not "all" isoforms (the SIRV set has more).
10. **"Matching" terminology.** Fig. 1a caption: supported = "matching a lncRNA locus" vs [M2-2]: "reciprocal overlap of at least 0.5". In [M3-2] matching is "one-to-one at reciprocal overlap ≥0.5". Clarify whether unit labels use one-to-one matching.

## 7. Overclaims and underclaims

**Overclaims**
- **Title, Abstract, [D3]:** a general statement about "locus-level transcript detection" based on one linear classifier whose training labels ignore exact ends (M1).
- **[R2-3]:** "The two kinds of correctness diverged on the same candidates". The locus-level side of the divergence is not significant (M6), and it may arise from the truth definition (M5).
- **[D2]:** "Unlinked CAGE and 3′-end data are well suited to finding and ranking transcribed units". Strict precision is about 0.16, about two-thirds of predictions are undecided, and IsoQuant reaches 0.749.
- **[D2]:** "A zero-training rule already solves most supported cases". This holds only in the 7% of start groups that are highly covered, with labels that favour high-expression ends (M2, M10).
- **[D1]:** the mechanism ("favours units that overlap long, well-transcribed regions") is asserted, not shown.
- **[R4-2]:** "This matters for how transcript-discovery tools are chosen". Linkage precision is identical, and the difference is output volume (M11).
- **[D3]:** that pairing is "a complementary dimension that existing scores do not capture". Full-length read support and FSM-type criteria already address it (M12).
- **[R1-3]:** "learned something real and portable". Transfer is evaluated partly on WTC11 training chromosomes (M8), and recall is not shown.

**Underclaims or omissions**
- The abstract omits the significant +5.5-point within-start gain in K562 (coding included). Learning can beat the strongest-end rule when data are larger. This is arguably the more constructive finding and deserves prominence.
- The strongest-end rule's margin over chance differs widely between datasets (+44, +48 and +29 points). Reporting raw 70.5–85.0% hides this, because chance ranges from 0.265 to 0.476.
- [D4]'s acknowledgement that the WTC11 test chromosomes were reused and that the comparison with the rule was post hoc should be stated in [R2-2] where the result is presented, not only in Limitations.