# Defined STAG2 knockout in K562: dataset and comparison design

## Experimental data

Antony et al. introduced the patient-derived **STAG2 c.1840C>T (p.R614\*)** nonsense
variant into K562 with CRISPR-Cas9 and homology-directed repair. The homozygous
clones lost STAG2 protein; the experiment also contains two heterozygous clones
and parental cells. GEO [GSE131448](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131448)
provides a gene-count matrix for 15 bulk RNA-seq libraries: three replicates for
each of five cell lines. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7288737/)
reports an additional synonymous PAM-site change in the null cells. Its exact
nucleotide is not specified in the downloadable count matrix, so a C>T-only
model input is an approximation to the cell-line genotype.

Downloaded count matrix:
`data/stag2_k562/GSE131448_RNASeq_allcounts_K562WT_STAG2mutants.txt.gz`
(MD5 `67a99b7032874accf5023e2f70794673`).

## Observed expression

`observed_expression.tsv` contains every one of the 63,677 measured genes. For
each sample, counts were divided by that library's total counts and multiplied
by one million (CPM); each clone's three CPM values were averaged. The reported
log2 fold change is `log2((clone_mean_CPM + 0.5)/(WT_mean_CPM + 0.5))`.
These CPM effects are exploratory summaries, not a differential-expression test.

STAG2 itself is 319.4 CPM in parental cells, 49.5 CPM in null clone A and
45.6 CPM in null clone B (log2 fold changes −2.68 and −2.79). Among the 13,411
genes with parental mean CPM ≥ 1, null-clone A and B log2 fold changes have
Pearson correlation 0.874. This is a measure of replicate-clone agreement,
not AlphaGenome prediction accuracy.

## Genes available for an AlphaGenome sequence comparison

The hg38 edit is `chrX:124063866 C>T` (1-based). The 1 MiB input centered on
that edit is `chrX:[123539577,124588153)` (0-based half-open). Using the local
GENCODE v24 GTF, 21 measured gene bodies fit entirely in this interval, but
only three have parental mean CPM ≥ 1:

| Gene | WT CPM | Null A CPM | Null B CPM | Null A log2FC | Null B log2FC |
|---|---:|---:|---:|---:|---:|
| THOC2 | 314.6 | 228.7 | 234.5 | −0.459 | −0.423 |
| XIAP | 67.9 | 65.4 | 64.5 | −0.054 | −0.072 |
| STAG2 | 319.4 | 49.5 | 45.6 | −2.679 | −2.793 |

The observed matrix allows us to analyze all measured genes genome-wide.
AlphaGenome's sequence input is limited to one 1 MiB region at a time. For a
gene on another chromosome, the model's DNA input is identical between the
reference and the STAG2-mutant condition, so tiling the genome cannot create
the observed **trans** response. The stop variant acts chiefly through STAG2
protein loss and probably nonsense-mediated RNA decay; a sequence-to-track
model has no explicit representation of the absent protein or edited-cell
state. Therefore correlation against genome-wide KO effects would be a model
scope test, not a fair measure of its sequence-variant accuracy. Even the
on-target STAG2 RNA reduction is not expected from a DNA-to-transcription model.

## A defensible next comparison

1. Run AlphaGenome once on the reference and `chrX:124063866 C>T` inputs,
   selecting the K562 RNA-seq track. Report predicted local RNA effects for
   all 21 fully contained genes, with the three well-expressed genes highlighted.
2. Compare with both null clones separately and with the heterozygous clones.
   State that only the stop SNV, not the unpublished PAM edit or K562 allele
   background, is represented in model input.
3. Keep the whole-transcriptome observed response as a separate table and
   visualization. A protein-perturbation-aware model would be needed to
   predict it from a STAG2 knockout.

For a direct test of AlphaGenome's RNA-expression variant predictions, a
precisely sequenced promoter or enhancer edit with matched RNA-seq is a better
next benchmark than a coding knockout. Such an edit changes the DNA regulatory
sequence that AlphaGenome consumes and has a plausible local cis effect.

## Other knockout datasets checked

- [Adamson et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5315571/):
  CRISPRi repression, not a DNA knockout.
- [Dixit et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5181115/):
  Cas9 knockout Perturb-seq of K562 transcription factors. The 13-day
  [scPerturb h5ad](https://zenodo.org/records/13350497) was downloaded and
  MD5-verified (`b594d224cf17b268cd7e02efc976cea7`); it has 19,268 cells,
  21,713 genes, and raw integer counts. Its guide labels do not determine the
  exact indel carried by each cell.
- [Superb-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407703/):
  K562 Cas9 edits measured alongside single-cell RNA-seq. The public
  [GEO GSE284207](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284207)
  10k-cell expression and edit-site matrices were downloaded. The assay
  includes a roughly 34-bp T7 donor insertion and variable accompanying
  indels; the provided matrix counts edited sites rather than giving a single
  exact diploid sequence per cell.
