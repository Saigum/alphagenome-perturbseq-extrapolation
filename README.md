# Biological data types: hands-on ENCODE example

Open [biological_data_types.ipynb](biological_data_types.ipynb) to compare real K562 total RNA-seq coverage, ATAC-seq accessibility, and CAGE 5′ end signal around the human **GAPDH** gene (GRCh38, chr12:6,533,500–6,539,300). The notebook includes executed tables and plots, assay explanations, interpretation questions, and links to the ENCODE records.

![K562 RNA-seq coverage, ATAC-seq accessibility, and CAGE 5′ end signal around GAPDH](gapdh_three_assays.png)

## Run the notebook

```bash
source ~/envs/meshgen/bin/activate
jupyter lab biological_data_types.ipynb
```

The notebook requires `numpy`, `pandas`, `matplotlib`, and IPython. All are present in the suggested environment. It reads local files and needs no internet connection.

## Data included

- `data/source/`: nine original ENCODE files (about 309 MB). BigWig files are genome-wide indexed signal tracks; the two `.bed.gz` files hold genome-wide ATAC peak and CAGE transcription-start-site calls. The additional files are the matched RNA-seq gene quantification TSV and GRCh38 GENCODE V24 GTF annotation.
- `data/regional_signal.tsv`: exact BigWig intervals in the notebook region, with `track`, `chrom`, zero-based `start`, exclusive `end`, and `value` columns.
- `data/atac_peaks_region.tsv` and `data/cage_tss_region.tsv`: original BED records overlapping the region, with a leading track column.
- `data/coverage_vs_gene_quant_chr12.tsv`: coverage-derived exon sums and ENCODE gene quantification values for 1,033 chromosome 12 protein-coding genes.
- `data/source_metadata.json`: file accessions, experiment links, output types, assemblies, replicate labels, sizes, download paths, and published MD5 checksums.

The source experiments are [RNA-seq ENCSR000AEL](https://www.encodeproject.org/experiments/ENCSR000AEL/), [ATAC-seq ENCSR962TDN](https://www.encodeproject.org/experiments/ENCSR962TDN/), and [CAGE ENCSR000CJN](https://www.encodeproject.org/experiments/ENCSR000CJN/). RNA and CAGE each use one biological replicate for the displayed signal; the CAGE consensus TSS file uses pooled replicates. The assays are from separate K562 samples.

## Reproduce or change the extract

`download_data.py` downloads the exact files listed in `FILES`, verifies MD5 checksums, and extracts `REGION`. It needs `requests` and `pyBigWig` in addition to the notebook packages. `compare_coverage_quant.py` computes the exon-sum comparison from the downloaded GTF, RNA BigWigs, and ENCODE gene quantification file. Edit `REGION` to inspect another locus, rerun the download script, and update the notebook's GAPDH-specific labels and annotation before interpreting the new region.

![Coverage-derived exon sums versus ENCODE gene quantification for chromosome 12 protein-coding genes](coverage_vs_gene_quant.png)

`make_notebook.py` is the notebook source generator. Running it overwrites the executed notebook, so rerun the notebook afterward to restore the saved outputs.

## Replogle K562 perturbation dataset

The authors' K562 genome-scale **Perturb-seq pseudobulk** expression matrices are in [`data/replogle_k562/`](data/replogle_k562/README.md). The raw and gemgroup Z-normalized `.h5ad` files each contain 11,258 perturbation groups × 8,248 genes. These profiles aggregate single-cell measurements by perturbation; they are not separate bulk RNA-seq libraries. `download_replogle_k562.py` downloads both from the authors' Figshare deposit and verifies their MD5 checksums.

`clean_replogle_k562.py` produces documented analysis-ready copies using the paper's 25-cell threshold and removes genes with nonfinite normalized values. The [dataset README](data/replogle_k562/README.md) explains the authors' preprocessing, the cleanup, and every output file.

## AlphaGenome local-expression comparison

[`alphagenome_eval/`](alphagenome_eval/README.md) compares AlphaGenome's predicted K562 expression changes for one-base coding deletions with observed Replogle K562 CRISPRi changes. Results are in [`runs/alphagenome/results.md`](runs/alphagenome/results.md).

![Observed CRISPRi log2 fold change versus predicted deletion log2 fold change, for target genes and other local genes](runs/alphagenome/effect_scatter.png)
