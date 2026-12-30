# AlphaGenome K562 local expression comparison

## Completed run

The public `google/alphagenome-fold-0` model was run on an H200 Mithril
instance for 1,813 selected Replogle K562 perturbation groups. For each group,
one seeded single-base coding deletion was placed in the target gene, and
reference and edited 1,048,576-bp windows were predicted. The K562 polyA-plus
RNA-seq signal was summed over the union of each fully contained measured
gene's exons, then divided by exon length. Observed group and control mean
UMIs per cell were each normalized to CPM. Log2 fold changes were compared.
The output contains 15,657 unique gene–perturbation pairs, all matched to the
manifest, with finite nonnegative signals.

| Measure | Target genes | Other local genes |
|---|---:|---:|
| Pairs | 1,813 | 13,844 |
| Perturbations represented | 1,813 | 1,737 |
| Pearson effect correlation | -0.053 | -0.025 |
| Spearman effect correlation | -0.048 | 0.016 |
| Pearson 95% perturbation bootstrap interval | [-0.094, -0.012] | [-0.054, 0.002] |
| Median absolute predicted log2 change | 0.051 | 0.0049 |
| Median absolute observed log2 change | 2.280 | 0.167 |
| Mean absolute error, model | 2.280 | 0.2510 |
| Mean absolute error, zero-change baseline | 2.291 | 0.2509 |

The model predicts changes near zero for most coding deletions. Its local
non-target predictions do not improve over a zero-change baseline in this
comparison. The small negative target correlation is not evidence of useful
predictive accuracy. The 95% intervals resample perturbation groups, because
multiple local genes from one perturbation are dependent.

Changing the observed CPM pseudocount from 0.1 to 10 and the predicted-signal
pseudocount from 0.0001 to 0.01 leaves the Pearson effect correlations near
zero (targets -0.065 to -0.011; other local genes -0.032 to -0.017).

## What this can and cannot tell us

This is **not a CRISPR knockout accuracy benchmark**. Replogle's observed
perturbations use CRISPRi to repress transcription. A coding deletion may or
may not disrupt the protein or induce RNA decay, and it generally does not
silence the promoter. AlphaGenome takes local DNA sequence as input; it does
not simulate protein loss, downstream *trans* regulation, or distant genes
outside its 1 MiB window. The selected deletion is not the experimental guide
RNA edit. The observed data are pseudobulk UMI means from single cells, while
the predicted signal is a model-normalized continuous RNA-seq track. Their
absolute values are not directly comparable; only within-gene log fold
changes were scored.

For a fairer AlphaGenome benchmark, compare experimentally characterized
cis-regulatory sequence variants or promoter perturbations with matched
cell-line expression measurements, and keep actual knockout response as a
separate biological question.

## Files

- `jobs.jsonl`: planned windows, variants, exon coordinates, and observed CPM
- `predictions.tsv`: model reference/alternate exon sums and means per gene
- `comparison.tsv`: predicted and observed log2 changes per pair
- `metrics.json`: full metrics and bootstrap intervals
- `effect_scatter.png`: effect comparison plot
- `full.log`: remote worker progress log
- `mithril_run.json`: run provenance and cleanup status

The remote Hugging Face token was removed and the Mithril spot bid was
confirmed `Terminated` after the results were retrieved.
