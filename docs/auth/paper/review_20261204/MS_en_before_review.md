# Locus-level transcript detection does not guarantee accurate molecular endpoint pairing

@authors [Author names and affiliations to be added]

## Abstract

{A} Transcription start and end sites are routinely measured separately, by cap analysis of gene expression (CAGE) and by 3′-end sequencing, and these unlinked measurements are increasingly used to annotate transcripts where full-length reads are unavailable. Whether a model that detects transcribed loci better from such evidence also decides better which start and which end belong to the same RNA molecule has not been tested directly. We trained a locus-level model on CAGE and 3′-end evidence in human WTC11 cells, with independent long-read replicates as labels. On held-out chromosomes it raised the precision of predicted long non-coding RNA (lncRNA) units from 0.18 to 0.49 at similar recall, and a frozen copy transferred to H1 cells. When the same evidence was used to choose the end of each transcription start, however, the locus-level models were worse than a zero-training rule that picks the strongest 3′ end, by 9.6 and 17.0 percentage points in WTC11 and H1. Across three cell lines and two single-molecule assays, this rule ranked a molecule-supported end first in 70.5–85.0% of eligible start groups, and models trained within start groups added observed improvements of 0–3.5 points. Gains in locus-level detection therefore need not transfer to transcript-unit definition, and the two should be benchmarked separately.

## Introduction

{I1} Long non-coding RNAs make up a large and still incompletely annotated part of the human transcriptome [1,2]. Their annotation depends more on transcript-level evidence than that of protein-coding genes, because they lack open reading frames and conserved coding signatures. Full-length long reads give the most direct evidence of where a transcript starts and ends [3,4], but most samples are profiled with cheaper assays that measure the two ends separately: CAGE marks capped 5′ ends [5,6], and 3′-end sequencing marks polyadenylation sites [7]. Combining such end evidence with transcript models has improved the 5′ ends of human lncRNA catalogues [6] and guides transcript assembly [8].

{I2} The quality of transcript models is usually judged at the level of loci or of individual transcript parts. Benchmarks such as LRGASP score predictions by agreement with reference transcripts and by support for their start sites, end sites and splice junctions [9]; quality-control tools report the same kinds of support for each model [10,11], and recent controls test reconstruction on single-isoform genes [12]. These measures reward a model for placing a unit where transcription is observed. They do not ask whether the start and the end assigned to one unit come from the same molecule.

{I3} That distinction is biologically real. Jointly sequencing both ends of individual molecules revealed extensive isoform diversity hidden among overlapping transcripts [13], TIF-Seq2 resolved overlapping human transcription units that short reads could not separate [14], and long-read catalogues now describe transcripts as combinations of start site, intron chain and end site [15]. Start and end choices are also coupled in genomic order [16]. It is therefore known that separately measured ends cannot, in general, define transcript units. What is not known is how a computational model that improves at the locus level behaves when the same evidence is used to pair ends: whether its gains carry over, vanish or reverse.

{I4} Here we measure this transfer directly. We train a model that discriminates supported from unsupported lncRNA units using only unlinked end evidence and genomic context, show that it improves locus-level precision substantially and transfers to a second cell line, and then evaluate the same evidence on a molecular task: choosing the end that belongs to each start, with linked single-molecule ends as ground truth. In three cell lines and two single-molecule assays, a zero-training rule that picks the strongest 3′ end recovers most supported pairings, learned within-start models add little, and models trained for locus-level detection are worse than the simple rule.

## Results

### Unlinked end evidence supports a large gain in locus-level discrimination

{R1-1} We first asked how far unlinked end evidence can separate real from spurious lncRNA units. In WTC11 induced pluripotent stem cells, we paired each CAGE start with the 20 nearest downstream 3′-end sites from QuantSeq and labelled each candidate unit with two independent PacBio replicates that were not used anywhere else (Fig. 1a; Methods). A unit was supported if it matched a lncRNA locus observed in both replicates, unsupported if it overlapped no observed transcript on its strand, and otherwise left undecided. A logistic-regression model on 18 features of the start, the end and the span chose one unit per start; a fraction of the top-scoring units was kept, with the fraction fixed on training chromosomes.

{R1-2} On five held-out chromosomes (312 truth loci), the model reached a precision of 0.488 (95% CI 0.417–0.561) among decided units, compared with 0.182 for an evidence-only rule that pairs each start with the farthest of its three nearest ends and 0.300 for the best simple rule, at similar recall (0.330, 0.298 and 0.295; Fig. 1b). The gain came almost entirely from removing unsupported units, which fell from 418 to 108, while supported units rose from 93 to 103 (Fig. 1c). No single feature or small feature set reproduced it: start tags, 3′ signal, geometry and a five-feature signal-and-density model reached 0.16–0.23 (Fig. 1d). Full-length long reads remained better: IsoQuant [4] on a third PacBio replicate reached a precision of 0.749 at a recall of 0.401, and StringTie2 [19] 0.476 at 0.420.

{R1-3} The model also transferred. Frozen after training on WTC11 and applied unchanged to H1 embryonic stem cells, with start evidence from FANTOM5 CAGE instead, it raised precision from 0.149 for the evidence rule to 0.327 (difference +0.177, 95% CI 0.139–0.218; Supplementary Fig. S1). By locus-level criteria, then, the model had learned something real and portable from unlinked end evidence.

[[FIG1]]

### Locus-level gains do not carry over to choosing the end of a start

{R2-1} We next asked whether the same evidence identifies which end belongs to a given start. For each CAGE start, we ranked its candidate ends and asked whether the top-ranked end was linked to the start by single molecules. The labels came from the full-length reads of a third WTC11 replicate: an end was supported if at least two reads began within 100 nt of the start and ended within 100 nt of that end, and competing if no read did (Fig. 2a). We evaluated the 261 start groups on held-out chromosomes that had local read coverage, at least one supported end and at least one competing end (of 3,856 start groups with candidates; Supplementary Table S4). These groups had on average 14.0 candidate ends, of which 3.1 were supported.

{R2-2} A zero-training rule that picks the end with the most 3′-end reads ranked a supported end first in 70.5% of groups, compared with 26.5% expected by chance and 35.6% for a distance rule (Fig. 2b). A conditional logistic model trained within start groups on all 18 features did not improve on it (70.9%; difference +0.4 points, 95% CI −1.0 to +2.0), and a five-feature model chose the same end as the rule in every group. The locus-level model, applied to the same candidates, ranked a supported end first in only 60.9% of groups, 9.6 points below the rule (95% CI −16.5 to −4.0).

{R2-3} The two kinds of correctness diverged on the same candidates (Fig. 2c). Of 1,723 candidate ends whose unit matched a truth locus, only 441 (26%) were linked to their start by at least two molecules; of 805 molecule-supported ends, 364 (45%) did not match a truth locus. Accordingly, on the same 261 groups the locus-level model chose an end matching a truth locus somewhat more often than the five-feature model (+6.5 points, 95% CI −1.8 to +15.9) but a molecule-supported end markedly less often (−9.6 points; Fig. 2d). Stricter read filters (mapping quality, soft clipping and internal priming) left the pattern unchanged: in 100 groups, the strongest-end rule, the within-start model and the locus-level model reached 64.0%, 65.0% and 49.0%.

[[FIG2]]

### The pattern replicates in a second cell line and in an independent single-molecule assay

{R3-1} We repeated the evaluation in H1 cells with rules fixed in advance, using molecule labels from two H1 PacBio replicates and, as the locus-level model, the frozen WTC11-trained model of the transfer analysis (Fig. 3; Table 1). In 153 eligible groups, the strongest-end rule and the within-start model both ranked a supported end first in 85.0% of groups. The frozen locus-level model reached 68.0%, 17.0 points below the rule (95% CI −27.2 to −7.3). The deficit of the locus-level model therefore replicated. Although the within-start model and the rule had identical point estimates, the confidence interval (−7.2 to +7.2 points) did not exclude an improvement larger than the prespecified margin of five points, so the prespecified overall verdict for H1 was inconclusive (Supplementary Table S1).

{R3-2} PacBio cDNA reads can be truncated at their 5′ ends and favour shorter molecules, which could make the strongest end look better than it is. We therefore turned to K562 cells, in which TIF-Seq2 sequences the capped 5′ end and the 3′ end of the same molecule [14]. Starts came from FANTOM5 CAGE and candidate ends from 3′T-fill, a separate 3′-end assay [7]. In 260 eligible non-coding groups, the strongest-end rule ranked a linked end first in 76.2% of groups, 28.6 points above chance (95% CI 19.0–36.3). A five-feature within-start model reached 79.6%, an observed improvement of 3.5 points (95% CI −2.6 to +9.1) that neither excludes a gain above five points nor establishes one.

{R3-3} With coding loci included (4,781 groups), the within-start model improved on the rule by 5.5 points (95% CI 3.0–7.8). The fitted model gave large weight to geometry: spans that contained another start or were long scored lower. A deterministic rule that took the strongest end among spans containing no other start did not reproduce the gain (82.5% versus 81.7% for the strongest end and 87.2% for the model), so the improvement reflects a combination of signal and geometry rather than a single structural constraint. Learning can therefore add pairing information beyond end strength, but in all three cell lines its observed contribution was small compared with that of end strength itself (Fig. 3b). Results were consistent across matching windows, coverage strata, read filters and an imatinib-treated K562 sample (Supplementary Figs. S2 and S3).

[[FIG3]]

[[TABLE1]]

### Support for each transcript part does not establish their linkage

{R4-1} The same separation appears when full-length reads are available. We built endpoint-swap decoys from spike-in SIRV transcripts by combining the start of one isoform, the intron chain of a second and the end of a third (Fig. 4a). In WTC11 CapTrap-PacBio reads, which enrich capped, polyadenylated molecules [17], all 1,386 assessable decoys were supported at their start, at every junction and at their end, with at least as many end reads as the 59 true isoforms. Yet only 80 decoys (5.8%) had a single read spanning the whole model, against all 59 true isoforms (Fig. 4b). Most of these 80 were near-copies of the isoform that donated the intron chain, with both ends within 200 nt of its ends.

{R4-2} This matters for how transcript-discovery tools are chosen. Among the eleven LRGASP WTC11 PacBio submissions [9], choosing the tool that ranks first on the reference-match metric (Bambu [20]) would recover 62% fewer molecule-confirmed lncRNA models (95% CI 55–69%) at loci with ambiguous pairing than the tool that recovers the most (Supplementary Fig. S4 and Table S3). The two tools confirmed the same fraction of their models (0.312 and 0.308; difference −0.004, 95% CI −0.056 to 0.047); the difference came from output volume (853 versus 2,276 models). Protein-coding loci behaved the same way.

{R4-3} Two WTC11 loci show how locus-level and molecular correctness part ways (Fig. 4c,d). At a start on chromosome 6, the only end linked by molecules lay 5.5 kb downstream and carried 107 linking reads and the strongest 3′ signal. The locus-level model chose an end 43.5 kb downstream that completed a unit matching an annotated long-read locus but was linked to the start by no molecule. At a start on chromosome 2, the model again chose a locus-matching end with no linking molecule over the strongest end, which was supported by 30.

[[FIG4]]

## Discussion

{D1} A model trained on unlinked end evidence learned to tell transcribed lncRNA units from spurious ones, and what it learned transferred between cell lines and CAGE sources. The same evidence, scored by the same model, chose the end of a given start less accurately than simply taking the strongest 3′ end, in both cell lines where a locus-level model could be tested. Improvement on one annotation objective thus did not carry over to a closely related one, and in this case reversed. The locus-level model favours units that overlap long, well-transcribed regions; molecules, in contrast, often end at the strongest nearby polyadenylation site, which can lie well inside such a region.

{D2} For lncRNA annotation from cheap end evidence, this separates two uses. Unlinked CAGE and 3′-end data are well suited to finding and ranking transcribed units, which is where the locus-level model is strong. Deciding which start and end form a transcript unit is a different problem. A zero-training rule already solves most supported cases, and learned models add little beyond it: up to a few percentage points in the cell lines we tested, with a real but small gain in K562 when coding loci are included. Assigning ends beyond this requires molecular linkage, from full-length reads or end-pairing assays such as TIF-Seq2 [13,14].

{D3} For benchmarks, the implication is that locus-level and molecule-level accuracy should be reported separately, with a strongest-end rule as a baseline for the latter. Metrics that reward support for each part of a model, including CAGE and polyA support at its two ends, cannot distinguish correct from rearranged combinations of parts: decoys built from correct parts were supported everywhere and linked almost nowhere. Recent controls based on single-isoform genes [12] and read-level quality metrics [11] address related problems; the pairing of ends at multi-isoform loci is a complementary dimension that existing scores do not capture.

{D4} Several limitations apply. Top-1 accuracy measures whether a supported end is ranked first within eligible start groups, which require local coverage and both supported and competing ends; it is not the recall of all true pairings, and most start groups did not qualify. PacBio cDNA reads favour shorter molecules, and TIF-Seq2 has its own length bias; the K562 analysis also used 3′-end data from the same study as its molecular labels. Long-read truth depends partly on the reference annotation through transcript classification. Two locus-level models were tested, in two stem-cell lines; the test chromosomes had been used once before at the locus level. In H1 and K562, the confidence intervals for the within-start models do not exclude gains of up to nine points.

{D5} Cheap end evidence is valuable for detecting where transcription occurs. Defining what a transcript unit is requires evidence that links its ends, and annotation methods and benchmarks will be more informative if they evaluate the two tasks separately.

## Methods

### Data

{M1-1} WTC11 data were from LRGASP [9]: single-strand CAGE for six samples (GEO GSM5625727–GSM5625732), QuantSeq in three replicates (ENCODE ENCFF603KSV, ENCFF937BYX and ENCFF004EPK), PacBio cDNA replicate 1 alignments (ENCFF373TKM) and TALON transcript tables for replicates 2 and 3 (ENCFF527KWD with ENCFF798DWV, and ENCFF486EKE with ENCFF422CGK). For H1 we used FANTOM5 CAGE for three day-0 replicates (CNhs14067, CNhs14068 and CNhs13964) in hg38 decomposition-based peaks [5], LRGASP QuantSeq (ENCFF138ZWV, ENCFF215NMJ and ENCFF970YYF), and PacBio cDNA alignments and TALON tables from ENCODE experiment ENCSR271KEJ (alignments ENCFF213XDA, ENCFF281VKZ and ENCFF250BDM). For K562 we used TIF-Seq2 boundary tables and 3′T-fill profiles from GEO GSE140912 (DMSO controls GSM4190169–GSM4190172; imatinib GSM4190173–GSM4190176) [14] and FANTOM5 CAGE (CNhs12334, CNhs12335 and CNhs12336). The genome was GRCh38 with soft-masked repeats; GENCODE v41 protein-coding genes defined coding loci [1].

### Truth loci and candidate units

{M2-1} Truth transcripts were those observed in both of two PacBio replicates (TALON count at least 1; novelty Known, NIC, NNC, Antisense or Intergenic; novel single-exon models removed). Transcripts were classed as lncRNA by GENCODE gene type or a novel gene status and clustered into loci by exon overlap on the same strand; loci of at least 200 bp were kept. Chromosomes were split once, before any candidate was generated: 14 for training and 5 for testing (chr2, 6, 10, 16 and 22), and in H1 four further chromosomes were added to the test set (chr9, 12, 13 and 20).

{M2-2} Starts were CAGE clusters with at least two pooled tags, positioned at their most-tagged base. Ends were 3′-end sites supported by at least two of three replicates. Each start was paired with its 20 nearest downstream sites on the same strand within 50 kb; spans shorter than 200 bp were removed. A candidate unit was supported if its span had a reciprocal overlap of at least 0.5 with a truth lncRNA locus, unsupported if it overlapped no transcript observed in either truth replicate on its strand, and undecided otherwise.

### Locus-level model and rules

{M3-1} Eighteen features described the start (tags, supporting samples, peak width, dominant-position share, antisense tags within 500 bp, CpG island and GC content within 500 bp), the end (supporting replicates, signal, downstream A content, upstream polyadenylation hexamer and distance rank) and the span (length, internal starts and ends, same- and antisense-strand coding overlap and repeat fraction). An L2-regularised logistic regression (C = 1) was trained on supported versus unsupported units of the training chromosomes. For prediction, each start kept its highest-scoring unit; units were accepted greedily by score without same-strand overlap, units overlapping a protein-coding gene on the same strand were removed, and the top fraction q of units per chromosome was kept. q was chosen by leave-one-chromosome-out cross-validation as the most precise value whose recall was at least that of the evidence rule (q = 0.53). The evidence rule paired each start with the farthest of its three nearest ends and accepted units greedily by CAGE tags. Six simple rules (nearest end; CAGE-tag threshold; end-quality filter; removal of bidirectional starts; CpG-island starts; and their combination) were evaluated on the same candidates, and the best rule was the one with the highest cross-validated precision at the same recall constraint. For H1, starts were taken from DPI peaks, tag-based features were normalised to counts per million, and the WTC11 model and q were applied unchanged.

{M3-2} Predictions were matched to truth loci one-to-one at a reciprocal overlap of at least 0.5. Recall was the fraction of truth loci matched; precision was supported over supported plus unsupported predictions, and strict precision was supported over all predictions. Confidence intervals came from 2,000 resamples of 1-Mb genomic blocks, with the same resamples for all methods.

### Molecule-level pairing

{M4-1} For each start, the candidate ends with no same-strand coding overlap formed a group. With PacBio data, a read linked the start to an end if its 5′ end lay within 100 nt of the start and its 3′ end within 100 nt of the end on the same strand. An end was supported if at least two reads linked it and competing if none did. A group was eligible if it had local coverage of at least ten reads starting within 100 nt of the start, at least one supported end and at least one competing end. Methods ranked the ends of a group: random choice (expected value); a distance rule (farthest of the K nearest ends, K chosen on training chromosomes); the strongest-end rule (most 3′-end reads, ties to the nearer end); the frozen locus-level model; and conditional logistic models trained within groups on training chromosomes, with either five features (end signal, supporting replicates, length, internal end sites and internal starts) or all 18. Top-1 accuracy was the fraction of groups whose top-ranked end was supported. In WTC11, molecule labels came from replicate 1, which was not used for the truth loci; in H1 from replicates 1 and 3 pooled. Stricter read filters required mapping quality of at least 30, soft clipping of at most 30 nt at each end, a TALON internal-priming fraction of at most 0.5 and assignment of each read to its nearest end.

{M4-2} In K562, linked ends came from TIF-Seq2 molecules (boundary tables of the two DMSO replicates, deduplicated by UMI and processed by the original authors independently of the 3′T-fill data). Candidate ends were 3′T-fill sites, obtained by clustering 3′-end positions within 50 nt and keeping clusters with reads in both replicates and at least three in total; 96% of TIF-Seq2 molecules ended within 100 nt of such a site on training chromosomes. Starts were FANTOM5 K562 CAGE in DPI peaks. The within-start model used end signal, length, distance rank, internal end sites and internal starts. Eligibility, Top-1 and confidence intervals followed the PacBio analyses.

### Spike-in decoys and long-read submissions

{M5-1} WTC11 CapTrap-PacBio reads (ENCODE ENCSR309IKK) were aligned to GRCh38 with SIRV sequences using minimap2 [18] without annotation, keeping spliced primary alignments with mapping quality of at least 10. A model was assessable if at least three reads had a 5′ end within 50 nt of its start and three a 3′ end within 50 nt of its end; marginally supported if, in addition, every intron was observed in some read; and jointly supported if one read had its exact intron chain with both ends within 50 nt. Decoys combined, within a SIRV gene, the start, intron chain and end of annotated isoforms not all from the same isoform. For the eleven LRGASP WTC11 cDNA-PacBio submissions, molecule-confirmed models were counted at loci with at least two read-supported start clusters and two end clusters, and linkage precision was the number of distinct jointly supported models divided by all multi-exon models reported at those loci.

### Prespecification and statistics

{M6-1} Decision rules for the main comparisons were fixed before test data were read; all thresholds, decisions and deviations are listed in Supplementary Table S1. Analyses added after reading a test set are marked there as post hoc.

### Data and code availability

{M7-1} All data are public under the accessions above. Code, frozen models, candidate tables and per-group predictions are available at [GitHub repository URL] and archived at [Zenodo DOI].

### Use of AI tools

{M8-1} Large language models (Anthropic Claude and OpenAI ChatGPT) assisted with code development, analysis planning and drafting of the text. The authors reviewed the protocols, code, results and text and take full responsibility for the content.

## Figure legends

{F1} **Fig. 1 | Unlinked end evidence supports a large gain in locus-level discrimination.** **a**, Candidate units pair each CAGE start with nearby 3′-end sites; held-out long-read replicates label each unit as supported (matching a lncRNA locus), unsupported (no overlapping transcript) or undecided. **b**, Precision among decided units versus recall of truth loci on five held-out WTC11 chromosomes; bars are 95% confidence intervals from 1-Mb block resampling. **c**, Composition of predicted units, coloured as in **a**; numbers above the bars are unsupported units. **d**, Held-out precision of models restricted to subsets of the features, each with the fraction of units kept chosen in the same way.

{F2} **Fig. 2 | Locus-level gains do not carry over to choosing the end of a start.** **a**, The pairing task: the candidate ends of one start are ranked, and Top-1 accuracy is the fraction of start groups whose top-ranked end is linked to the start by at least two single molecules. **b**, Top-1 accuracy in 261 eligible WTC11 start groups on held-out chromosomes; bars are 95% confidence intervals. **c**, All 3,655 candidate ends of these groups, cross-classified by whether their unit matches a truth locus and whether they are molecule-supported. **d**, On the same groups, the fraction whose top-ranked end matches a truth locus and the fraction whose top-ranked end is molecule-supported, for the five-feature model and the locus-level model; numbers are differences with 95% confidence intervals.

{F3} **Fig. 3 | The pattern replicates across cell lines and single-molecule assays.** **a**, Top-1 accuracy of random choice, the strongest-end rule, a within-start model and the frozen locus-level model in WTC11 and H1 (PacBio) and K562 (TIF-Seq2); no locus-level model was available for K562. **b**, Paired differences in Top-1 accuracy with 95% confidence intervals; the shaded band marks ±5 points.

{F4} **Fig. 4 | Support for each transcript part does not establish their linkage.** **a**, Construction of an endpoint-swap decoy in a SIRV spike-in gene; reads from different molecules can support each part separately. **b**, Fraction of assessable SIRV isoforms and decoys whose start, junctions and end are each supported, and whose whole structure is covered by one read. **c**,**d**, Candidate ends of two WTC11 starts: bars show 3′-end signal (yellow, units that match a truth locus), dots show linking molecules, and labels mark the ends chosen by the five-feature model (which coincides with the strongest end) and by the locus-level model.

## References

1. Frankish A, et al. GENCODE: reference annotation for the human and mouse genomes in 2023. Nucleic Acids Res. 2023;51:D942–D949.
2. Uszczynska-Ratajczak B, et al. Towards a complete map of the human long non-coding RNA transcriptome. Nat Rev Genet. 2018;19:535–548.
3. Lagarde J, et al. High-throughput annotation of full-length long noncoding RNAs with capture long-read sequencing. Nat Genet. 2017;49:1731–1740.
4. Prjibelski AD, et al. Accurate isoform discovery with IsoQuant using long reads. Nat Biotechnol. 2023;41:915–918.
5. FANTOM Consortium and the RIKEN PMI and CLST (DGT). A promoter-level mammalian expression atlas. Nature. 2014;507:462–470.
6. Hon CC, et al. An atlas of human long non-coding RNAs with accurate 5′ ends. Nature. 2017;543:199–204.
7. Wilkening S, et al. An efficient method for genome-wide polyadenylation site mapping and RNA quantification. Nucleic Acids Res. 2013;41:e65.
8. Schon MA, et al. Bookend: precise transcript reconstruction with end-guided assembly. Genome Biol. 2022;23:143.
9. Pardo-Palacios FJ, et al. Systematic assessment of long-read RNA-seq methods for transcript identification and quantification. Nat Methods. 2024;21:1349–1363.
10. Pardo-Palacios FJ, et al. SQANTI3: curation of long-read transcriptomes for accurate identification of known and novel isoforms. Nat Methods. 2024;21:793–797.
11. Keil N, et al. Quality assessment of long read data in multisample lrRNA-seq experiments using SQANTI-reads. Genome Res. 2025;35:987–998.
12. Liu T, et al. TUSCO: benchmarking transcriptome reconstruction with endogenous single-isoform controls. Nat Commun. 2026. doi:10.1038/s41467-026-72089-1.
13. Pelechano V, Wei W, Steinmetz LM. Extensive transcriptional heterogeneity revealed by isoform profiling. Nature. 2013;497:127–131.
14. Wang J, et al. TIF-Seq2 disentangles overlapping isoforms in complex human transcriptomes. Nucleic Acids Res. 2020;48:e104.
15. Reese F, et al. The ENCODE4 long-read RNA-seq collection reveals distinct classes of transcript structure diversity. bioRxiv. 2023. doi:10.1101/2023.05.15.540865.
16. Calvo-Roitberg E, et al. mRNA initiation and termination are spatially coordinated. Science. 2025;390:eado8279.
17. Carbonell-Sala S, et al. CapTrap-seq: a platform-agnostic and quantitative approach for high-fidelity full-length RNA sequencing. Nat Commun. 2024;15:5278.
18. Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics. 2018;34:3094–3100.
19. Kovaka S, et al. Transcriptome assembly from long-read RNA-seq alignments with StringTie2. Genome Biol. 2019;20:278.
20. Chen Y, et al. Context-aware transcript quantification from long-read RNA-seq data with Bambu. Nat Methods. 2023;20:1187–1195.
