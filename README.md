# Do three assays classify breast tumours better than one?

A comparison of mRNA, microRNA and protein data using the [mixOmics breast.TCGA example](https://github.com/mixOmicsTeam/mixOmics/blob/master/data/breast.TCGA.rda). Source study data come from [The Cancer Genome Atlas](https://www.cancer.gov/ccg/research/genome-sequencing/tcga). The analysis uses a processed teaching subset with three subtype labels.

![Balanced accuracy by assay combination](results/comparison.svg)

**The simplest mRNA model had the highest balanced accuracy in this comparison.** On 70 held-out tumours it assigned 68 labels correctly. Combining mRNA and microRNA gave 66 correct labels. Two cases are too small a margin to establish general superiority. In the five-fold comparison, the three-assay model reached 95.4% balanced accuracy versus 96.8% with mRNA alone.

## Why split the evaluation?

The 150 training samples have 200 mRNA measurements, 184 microRNAs and 142 proteins. The 70 test samples lack proteins. Imputing an entire missing assay would add assumptions the test set cannot check. I therefore compare five models in the same stratified training folds and report holdout results only for the three models using available assays.

## Method

Run `Rscript analysis.R` from this directory with R 4.5.0. No additional packages are needed. The script downloads the source data once, checks the expected MD5 and stops on mismatched row identifiers, overlapping samples, missing measurements or reordered features. The subtype vector has no identifiers and relies on the supplied sample order.

1. Fit a mean and standard deviation for each feature using only the training portion of each fold. Drop features with zero training variance.
2. Compute the average standardised profile for each subtype. Assign each held-out tumour to its nearest subtype using mean squared distance. Averaging distances within each assay gives each assay equal weight in combined models.
3. Report the mean of the three subtype recalls as balanced accuracy. For example, the held-out mRNA model correctly classified 19/21 Basal, 14/14 Her2 and 35/35 LumA samples. Ordinary accuracy gives LumA more weight simply because it is more common.
4. Check the classifier on a toy example and verify that all confusion matrices account for every sample.

[Metrics](results/metrics.csv) · [Confusion matrices](results/confusion.csv) · [R analysis](analysis.R)

## Why might two measurements track together?

Across 28,400 mRNA–protein pairs in the training set, KDM4B RNA and ER-alpha protein showed a pooled Spearman correlation of 0.774. After removing the subtype means of the ranked measurements, the residual correlation was 0.329. The difference suggests that between-subtype variation contributes to the pooled association. CCNA2 and Cyclin B1 retained a stronger residual association (0.588, down from 0.803).

Compare the top 25 pairs [before](results/strongest_pooled.csv) and [after adjustment](results/strongest_adjusted.csv). These are exploratory rankings. No interaction, causality or multiple-testing claim follows from the ranking.

## Limits

The feature set was already processed before this exercise and subtype labels can reflect expression signatures. The internal split cannot rule out upstream feature selection bias. The three-assay result has no separate protein holdout. These figures describe the supplied benchmark and should not be used for diagnosis.
