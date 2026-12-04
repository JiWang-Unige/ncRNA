# Supplementary Information: Locus-level transcript detection does not guarantee accurate molecular endpoint pairing

## Supplementary Figures

[[FIGS1]]

[[FIGS2]]

[[FIGS3]]

[[FIGS4]]

[[FIGS5]]

## Supplementary Tables

[[TABLES1]]

[[TABLES2]]

[[TABLES3]]

[[TABLES4]]

[[TABLES5]]

[[TABLES6]]

## Supplementary Note 1. Earlier sequence-based models

{SN1-1} Before the analyses reported here, we tested whether a DNA-sequence model of lncRNA structure could add to unlinked end evidence. On four chromosomes held out from all model training (chr9, 12, 13 and 20; 165 truth loci), the evidence rule reached a recall of 0.436 and a precision among decided units of 0.220. Filtering its units with the sequence model left recall unchanged and raised precision to 0.225. The filter removed 551 units, 530 of which overlapped protein-coding transcripts; a same-strand mask of GENCODE protein-coding genes reproduces this effect without any sequence model and is used throughout the present study. These chromosomes are not part of the main analyses except as additional test chromosomes in H1.

## Supplementary Note 2. Self-inclusive marginal ranking in K562

{SN2-1} In K562, ranking candidate ends by the number of TIF-Seq2 molecules whose 3′ end lies near each end, regardless of where their 5′ end lies, placed a linked end first in 95.4% of eligible groups. This count includes the molecules that define the linked ends, so it is an upper bound rather than a baseline, and it is not used in the main text. It indicates that, when the 3′ ends are quantified in the same library as the pairs, the strongest end is almost always linked; the gap to the independent 3′T-fill assay (76.2%) mixes differences between 3′-end assays with this self-inclusion.

## Figure legends

{FS1} **Supplementary Fig. S1 | Locus-level transfer to H1.** The WTC11 model, frozen with its feature scaling and kept fraction, was applied to H1 with start evidence from FANTOM5 CAGE in DPI peaks. **a**, Precision among decided units versus recall of truth loci on nine held-out H1 chromosomes (255 truth loci), with 95% confidence intervals. **b**, Composition of predicted units: dark blue, supported; light blue, overlapping an observed transcript only (undecided); orange, unsupported (number above each bar).

{FS2} **Supplementary Fig. S2 | Robustness of molecule-level pairing.** Differences in Top-1 accuracy (95% confidence intervals) between the locus-level model and the strongest-end rule (left) and between the within-start model and the strongest-end rule (right), for matching windows of ±50 and ±200 nt, starts with at least 30 covering reads, stricter read filters, three pooled H1 replicates, groups whose supported end overlaps a truth lncRNA locus, K562 with coding loci and an imatinib-treated K562 sample. WTC11 subsets are compared with the five-feature model, which coincides with the strongest-end rule in the main analysis. Numbers in parentheses are eligible groups.

{FS3} **Supplementary Fig. S3 | Candidate ends by number of linking molecules.** For each method, the fraction of groups whose top-ranked end is linked by at least two, one or no molecules. Titles give the number of candidate ends in each class.

{FS4} **Supplementary Fig. S4 | Molecule-confirmed models among LRGASP submissions.** Each point is one of eleven WTC11 cDNA-PacBio submissions at loci with ambiguous pairing; point size scales with linkage precision. Orange, the submission ranked first by the reference-match metric; blue, the submission recovering most molecule-confirmed models.

{FS5} **Supplementary Fig. S5 | Molecule-level pairing with shallower, deeper and relative molecular labels (post hoc).** Differences in Top-1 accuracy between the strongest-end rule and random choice (blue), a within-start model and the strongest-end rule (green) and the frozen locus-level model and the strongest-end rule (orange). At 25% and 50%, each read or molecule was kept at random (20 resamples; points are means and bars the 2.5th–97.5th percentiles of the resamples); at full depth, with pooled replicates and with relative labels (supported, at least 10% of the molecules starting at the start; competing, none, with at least 30 such molecules), bars are 95% confidence intervals from 1-Mb block resampling. The shaded band marks ±5 points. Titles give the mean number of eligible groups at each depth.
