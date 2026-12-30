"""Build the self-contained teaching notebook from the downloaded data."""

from pathlib import Path

import nbformat as nbf


ROOT = Path(__file__).resolve().parent
cells = []


def md(source: str) -> None:
    cells.append(nbf.v4.new_markdown_cell(source.strip()))


def code(source: str) -> None:
    cells.append(nbf.v4.new_code_cell(source.strip()))


md(r"""
# Three ways to look at one part of the genome

**Real K562 data at the human GAPDH locus (GRCh38, chr12:6,533,500–6,539,300).** This notebook lets you inspect the values themselves and then compare what RNA-seq coverage, ATAC-seq accessibility, and CAGE-seq start-site signal mean. Every row comes from a specific ENCODE file; nothing in the plots is simulated.

**What to look for:** RNA-seq asks *where is RNA present along a transcript?* ATAC-seq asks *where can Tn5 reach DNA in chromatin?* CAGE asks *where are the capped 5′ ends of RNAs?* Their vertical scales are different and should not be compared as if they measured the same quantity.

The included `data/source/` directory holds original ENCODE BigWig, BED, GTF, and gene-quantification files. The small TSVs in `data/` contain regional signal extracts and a gene-level comparison, so this notebook runs offline with `pandas`, `numpy`, and `matplotlib`.
""")

md(r"""
## 1. Where the data came from

All three assays used **K562**, a human leukemia cell line, and all selected files use **GRCh38** coordinates. They are separate ENCODE experiments, not matched aliquots from one culture. The RNA-seq library is rRNA-depleted total RNA longer than 200 nt; the CAGE library is cellular long polyadenylated RNA. That sample preparation difference matters when interpreting a missing signal.

| Assay and experiment | Files used here | What the stored value is |
|---|---|---|
| [Total RNA-seq ENCSR000AEL](https://www.encodeproject.org/experiments/ENCSR000AEL/) | [plus ENCFF710RYW](https://www.encodeproject.org/files/ENCFF710RYW/), [minus ENCFF886IDW](https://www.encodeproject.org/files/ENCFF886IDW/), biological replicate 2 | ENCODE normalized strand-specific signal of uniquely mapped reads, **not a raw read count** |
| [ATAC-seq ENCSR962TDN](https://www.encodeproject.org/experiments/ENCSR962TDN/) | [fold-change BigWig ENCFF804AAS](https://www.encodeproject.org/files/ENCFF804AAS/), [IDR peak BED ENCFF002NSV](https://www.encodeproject.org/files/ENCFF002NSV/), biological replicate 1 | enrichment over expected background; peak calls are intervals of enriched accessibility |
| [CAGE ENCSR000CJN](https://www.encodeproject.org/experiments/ENCSR000CJN/) | [plus ENCFF662IFZ](https://www.encodeproject.org/files/ENCFF662IFZ/), [minus ENCFF748GUX](https://www.encodeproject.org/files/ENCFF748GUX/), replicate 1; [consensus TSS BED ENCFF698DQS](https://www.encodeproject.org/files/ENCFF698DQS/), pooled replicates | strand-specific signal of uniquely mapped 5′ tags; TSS BED gives reproducible start-site clusters |

For the coverage-versus-expression comparison later in this notebook, we also use [ENCFF201HGA](https://www.encodeproject.org/files/ENCFF201HGA/), the RNA-seq **gene quantification for replicate 2 from the same ENCODE analysis**, and [ENCFF824ZKD](https://www.encodeproject.org/files/ENCFF824ZKD/), the GRCh38 GENCODE V24 gene annotation. The RNA BigWigs and quantification file are all from ENCAN553ANW (GRCh38/V24).

`data/source_metadata.json` contains each ENCODE file record, including its URL, size, output type, replicate, and MD5 checksum. The download script verifies the checksums. [ENCODE's RNA-seq output guide](https://www.encodeproject.org/data-standards/encode4-bulk-rna/), [ATAC-seq output guide](https://www.encodeproject.org/data-standards/atac-seq/atac-encode4/), and [CAGE/RAMPAGE output guide](https://www.encodeproject.org/data-standards/rampage/) define these processed formats.
""")

code(r"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from IPython.display import display

HERE = Path.cwd()
if not (HERE / "data" / "regional_signal.tsv").exists():
    raise FileNotFoundError("Run this notebook from its project directory, next to data/.")

meta = json.loads((HERE / "data" / "source_metadata.json").read_text())
region = meta["region"]
signal = pd.read_csv(HERE / "data" / "regional_signal.tsv", sep="\t")
pd.DataFrame([
    {"track": name, "accession": item["accession"], "output_type": item["output_type"],
     "replicate": ", ".join(map(str, item.get("biological_replicates") or [])),
     "source_MB": round(item["file_size"] / 1e6, 2)}
    for name, item in meta["files"].items()
])
""")

md(r"""
## 2. What a data row looks like

A BigWig is a compressed, indexed binary file. The downloaded `regional_signal.tsv` exposes its underlying genomic intervals as text: `chrom`, zero-based `start`, exclusive `end`, and `value`. For example, `[6534519, 6534520)` describes one base. A gap between intervals is **no stored BigWig value**; for plots below, those gaps are drawn at baseline. The source files are still available if you want to inspect another locus.

The other two regional files are literal lines from ENCODE's compressed BED files, prefixed with a track name. BED also uses zero-based, half-open intervals. The ATAC file is narrowPeak: its first 10 data fields describe the interval and enrichment statistics. The CAGE file is an `idr_peak` BED with additional start-site fields; the first 7 data fields include its interval and strand.
""")

code(r"""
print("Signal rows (actual BigWig interval values):")
display(signal.head(8))
print("A few values at the strongest CAGE 5′ end:")
display(signal.query("track == 'cage_plus'").nlargest(8, "value"))

atac_raw = pd.read_csv(HERE / "data" / "atac_peaks_region.tsv", sep="\t", header=None)
cage_raw = pd.read_csv(HERE / "data" / "cage_tss_region.tsv", sep="\t", header=None)
print("ATAC peak BED rows overlapping the region:")
display(atac_raw)
print("CAGE consensus TSS BED rows overlapping the region:")
display(cage_raw)
""")

md(r"""
## 3. How the experiments produce these shapes

| | Wet-lab steps | Why the signal has this shape |
|---|---|---|
| **RNA-seq coverage** | Extract RNA from K562 cells; deplete abundant ribosomal RNA; fragment RNA and make a stranded cDNA library; sequence paired-end fragments; align reads to GRCh38 and compute normalized coverage. | Reads can cover many positions along a transcript. For a spliced mature RNA, exons tend to have much more coverage than introns, though library and mapping biases also shape the profile. This selected file reports *normalized signal of unique reads*, so a value of 10 is not literally 10 reads. |
| **ATAC-seq** | Isolate nuclei; Tn5 transposase inserts sequencing adapters into DNA it can access; sequence those fragments; align and compare the local signal to a background model; call peaks. | Open chromatin can create broader enrichment around promoters and enhancers. This file's y value is **fold change over control**, not number of fragments or a probability. A peak is a statistical interval, not a gene. |
| **CAGE-seq** | Isolate RNA and enrich capped full-length 5′ ends (cap trapping); sequence short tags from those ends; align tags by strand; group reproducible starts into TSS peaks. | Tags pile up sharply where capped transcripts begin. A CAGE peak measures promoter usage in this library, not RNA abundance over the gene body. The selected experiment used polyadenylated RNA. |

Method sources: [ENCODE RNA-seq standards](https://www.encodeproject.org/data-standards/encode4-bulk-rna/), [ENCODE ATAC-seq standards](https://www.encodeproject.org/data-standards/atac-seq/atac-encode4/), and the [RIKEN CAGE protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4094367/). The [CAGE/RAMPAGE processing guide](https://www.encodeproject.org/data-standards/rampage/) explains the consensus TSS output.
""")

code(r"""
START, END = region["start"], region["end"]
X = np.arange(START, END)

def values_for(track):
    # BigWig intervals are half-open. NaN means no interval stored at that base.
    values = np.full(len(X), np.nan)
    for row in signal.loc[signal.track == track].itertuples(index=False):
        values[max(row.start, START)-START:min(row.end, END)-START] = row.value
    return values

tracks = {name: values_for(name) for name in signal.track.unique()}

atac_peaks = atac_raw.iloc[:, 1:4].copy()
atac_peaks.columns = ["chrom", "start", "end"]
atac_peaks = atac_peaks.drop_duplicates()
cage_tss = cage_raw.iloc[:, [1, 2, 3, 7]].copy()
cage_tss.columns = ["chrom", "start", "end", "strand"]

fig, axes = plt.subplots(3, 1, figsize=(13, 8), sharex=True, constrained_layout=True)
colors = {"rna_plus": "#28609d", "rna_minus": "#9db6d4", "atac_signal": "#b45f27",
          "cage_plus": "#7c3b91", "cage_minus": "#b695c5"}

for name, ax in [("rna_plus", axes[0]), ("atac_signal", axes[1]), ("cage_plus", axes[2])]:
    ax.fill_between(X, np.nan_to_num(tracks[name], nan=0), step="post", color=colors[name], alpha=.85)
axes[0].plot(X, np.nan_to_num(tracks["rna_minus"], nan=0), color=colors["rna_minus"], lw=1)
axes[2].plot(X, np.nan_to_num(tracks["cage_minus"], nan=0), color=colors["cage_minus"], lw=1)

for ax in axes:
    ax.axvspan(6_534_517, 6_538_371, color="#777777", alpha=.08, zorder=-5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.ticklabel_format(style="plain", axis="x", useOffset=False)
for row in atac_peaks.itertuples(index=False):
    axes[1].axvspan(row.start, row.end, color="black", alpha=.12)
for row in cage_tss.itertuples(index=False):
    axes[2].axvspan(row.start, row.end, color="black", alpha=.12)

axes[0].set_ylabel("RNA-seq\nnormalized signal")
axes[1].set_ylabel("ATAC-seq\nfold change")
axes[2].set_ylabel("CAGE\n5′ tag signal")
axes[2].set_xlabel("GRCh38 chromosome 12 coordinate (zero-based)")
axes[0].set_title("K562 at GAPDH: gray span = annotated gene; dark spans = called peak/TSS interval")
axes[0].set_xlim(START, END)
plt.show()
""")

md(r"""
**Read the panels separately.** The strong plus-strand RNA-seq coverage across GAPDH says that RNA from this region is abundant in this library. The ATAC peak near the beginning of GAPDH supports accessible chromatin at its promoter. The narrow plus-strand CAGE spike places a dominant capped 5′ end very close to the annotated GAPDH start. The pale minus-strand traces show that strand is much weaker here. The gray gene span is [ENCODE's GRCh38 GAPDH annotation](https://www.encodeproject.org/genes/2597/); it is a gene boundary, not an exon model.
""")

code(r"""
# Zoom into the promoter so the one-base CAGE spike and broader ATAC signal are easier to compare.
lo, hi = 6_534_350, 6_534_750
subset = (X >= lo) & (X < hi)
fig, axes = plt.subplots(3, 1, figsize=(12, 7), sharex=True, constrained_layout=True)
for ax, name, label in zip(
    axes,
    ["rna_plus", "atac_signal", "cage_plus"],
    ["RNA-seq coverage", "ATAC-seq enrichment", "CAGE 5′ starts"],
):
    ax.fill_between(X[subset], np.nan_to_num(tracks[name][subset], nan=0),
                    step="post", color=colors[name])
    ax.axvline(6_534_517, color="black", ls="--", lw=1, label="annotated GAPDH start")
    ax.set_ylabel(label)
    ax.spines[["top", "right"]].set_visible(False)
axes[1].axvspan(6_534_027, 6_534_687, color="black", alpha=.1)
axes[2].axvspan(6_534_514, 6_534_582, color="black", alpha=.1)
axes[0].legend(loc="upper right")
axes[2].set_xlabel("GRCh38 chromosome 12 coordinate (zero-based)")
axes[2].set_xlim(lo, hi)
axes[2].ticklabel_format(style="plain", axis="x", useOffset=False)
plt.show()
""")

code(r"""
# Numbers you can check against the tables above.
cage_plus = signal.query("track == 'cage_plus'")
top = cage_plus.loc[cage_plus.value.idxmax()]
print(f"Highest plus-strand CAGE interval: chr12:{top.start:,}–{top.end:,}; value {top.value:.2f}")
print(f"Annotated GAPDH start: chr12:6,534,517; offset of CAGE maximum: {top.start - 6_534_517:+d} bp")
print(f"ATAC called peak overlaps annotated start: {any((atac_peaks.start <= 6_534_517) & (atac_peaks.end > 6_534_517))}")
print(f"CAGE consensus TSS overlaps annotated start: {any((cage_tss.start <= 6_534_517) & (cage_tss.end > 6_534_517))}")
""")

md(r"""
## 4. Does exon-summed coverage approximate ENCODE gene expression?

Here we test your proposed calculation on **all 1,033 GENCODE V24 protein-coding genes on chromosome 12** with matching ENCODE gene IDs. For each gene, `compare_coverage_quant.py` merges its exons, selects the plus or minus RNA BigWig according to gene strand, and computes `sum(overlap length × BigWig value)` over those exons. Dividing by the merged exon length gives mean exonic signal. This handles overlapping exons of one gene only once.

**These are the two gene vectors you asked to compare:**

| Vector | Where it comes from | Value for each gene |
|---|---|---|
| Your coverage-derived vector | Plus/minus RNA-seq BigWigs + exon annotation | Sum of coverage values at exonic bases |
| ENCODE bulk RNA-seq vector | The matched `ENCFF201HGA.tsv` gene-quantification file | RSEM `expected_count` (and, separately, TPM) |

The ENCODE TSV **is** a bulk RNA-seq result for this sample. With more samples, the gene-level column from each sample would become a column in a gene × sample matrix. `expected_count` is not literally your exon-sum calculation: RSEM estimates which gene generated each sequenced fragment, including uncertain assignments, whereas the BigWig reports coverage at genomic bases.

The published values come from RSEM. **`expected_count` is the estimated number of sequenced fragments assigned to a gene.** It can be fractional because RSEM distributes uncertain assignments probabilistically; it has not been normalized for library size or gene length. **TPM is an estimated *relative abundance*, adjusted for effective transcript length and scaled so the TPMs across the full quantified set sum to one million.** TPM is therefore not a read count or a known number of RNA molecules. Both columns are estimates from this experiment, not ground truth. [RSEM paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3163565/) · [ENCODE RNA-seq outputs](https://www.encodeproject.org/data-standards/rna-seq/long-rnas/)

The **left plot tests your proposed exon sum** against RSEM `expected_count`. The right plot compares mean exonic signal against RSEM TPM. Because BigWig signal and published values have different units, **each axis is separately rescaled to sum to one million over just the genes shown in that plot**. Thus the plotted x values are *rescaled shares*, not the original `expected_count` or TPM values; the table beneath the plots includes those original values. This scaling makes the shapes comparable, but does not turn the coverage-derived values into official CPM or TPM. To avoid unstable ratios at the detection limit, each plot includes genes with the relevant published value ≥1 and nonzero coverage; the sample sizes are reported.
""")

code(r"""
comparison = pd.read_csv(HERE / "data" / "coverage_vs_gene_quant_chr12.tsv", sep="\t")

# Use every matched chromosome-12 gene, including zero-expression genes.
all_exon_sums = comparison.exon_integrated_signal
all_bulk_counts = comparison.encode_expected_count
all_gene_summary = pd.DataFrame([{
    "genes": len(comparison),
    "Spearman_all_genes": all_exon_sums.corr(all_bulk_counts, method="spearman"),
    "Pearson_raw_values": all_exon_sums.corr(all_bulk_counts),
    "Pearson_log1p_values": np.log1p(all_exon_sums).corr(np.log1p(all_bulk_counts)),
    "both_zero": int(((all_exon_sums == 0) & (all_bulk_counts == 0)).sum()),
    "coverage_positive_RSEM_zero": int(((all_exon_sums > 0) & (all_bulk_counts == 0)).sum()),
}])
display(all_gene_summary.round(3))

def paired_shares(frame, coverage_col, encode_col):
    subset = frame[(frame[coverage_col] > 0) & (frame[encode_col] >= 1)].copy()
    subset["coverage_share"] = 1e6 * subset[coverage_col] / subset[coverage_col].sum()
    subset["encode_share"] = 1e6 * subset[encode_col] / subset[encode_col].sum()
    subset["abs_log2_ratio"] = np.abs(np.log2(subset.coverage_share / subset.encode_share))
    return subset

count_pair = paired_shares(comparison, "exon_integrated_signal", "encode_expected_count")
tpm_pair = paired_shares(comparison, "mean_exon_signal", "encode_TPM")

summary = pd.DataFrame([
    {"comparison": "Your exon sum vs RSEM expected_count",
     "genes": len(count_pair),
     "Spearman_r": count_pair.coverage_share.corr(count_pair.encode_share, method="spearman"),
     "median_fold_difference": 2 ** count_pair.abs_log2_ratio.median(),
     "90th_percentile_fold_difference": 2 ** count_pair.abs_log2_ratio.quantile(.9)},
    {"comparison": "Mean exon coverage vs RSEM TPM",
     "genes": len(tpm_pair),
     "Spearman_r": tpm_pair.coverage_share.corr(tpm_pair.encode_share, method="spearman"),
     "median_fold_difference": 2 ** tpm_pair.abs_log2_ratio.median(),
     "90th_percentile_fold_difference": 2 ** tpm_pair.abs_log2_ratio.quantile(.9)},
])
display(summary.round(3))

# Fold differences are meaningful only where both values are positive.
fold_difference = 2 ** count_pair.abs_log2_ratio
print(f"For {len(count_pair)} genes with positive RSEM counts, after separately rescaling both vectors:")
print(f"  median fold difference: {fold_difference.median():.3f}")
print(f"  90th percentile fold difference: {fold_difference.quantile(.9):.3f}")
print(f"  genes within twofold: {(fold_difference <= 2).sum()}/{len(count_pair)} ({(fold_difference <= 2).mean():.1%})")

fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
for ax, frame, title in [
    (axes[0], count_pair, "Your exon sum vs RSEM expected count"),
    (axes[1], tpm_pair, "Mean exon coverage vs RSEM TPM"),
]:
    ax.scatter(frame.encode_share, frame.coverage_share, s=13, alpha=.55, color="#28609d")
    lo = min(frame.encode_share.min(), frame.coverage_share.min())
    hi = max(frame.encode_share.max(), frame.coverage_share.max())
    ax.plot([lo, hi], [lo, hi], ls="--", color="#666666", lw=1)
    gapdh = frame[frame.gene_name == "GAPDH"]
    ax.scatter(gapdh.encode_share, gapdh.coverage_share, s=75, color="#b45f27", zorder=5)
    ax.annotate("GAPDH", (gapdh.encode_share.iloc[0], gapdh.coverage_share.iloc[0]),
                xytext=(6, -15), textcoords="offset points", color="#8a3d12")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("RSEM share, rescaled within plotted genes")
    ax.set_ylabel("Coverage-derived share, rescaled separately")
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)
plt.show()
""")

code(r"""
# Show original units as well as the comparable rescaled values for real genes.
example_names = ["GAPDH", "RPS26", "NACA", "APOLD1"]
examples = count_pair[count_pair.gene_name.isin(example_names)].copy()
examples["coverage_to_published_ratio"] = examples.coverage_share / examples.encode_share
display(examples[["gene_name", "strand", "exon_union_bp", "exon_integrated_signal",
                  "encode_expected_count", "coverage_share", "encode_share",
                  "coverage_to_published_ratio", "mean_exon_signal", "encode_TPM"]]
        .sort_values("encode_expected_count", ascending=False)
        .rename(columns={"exon_integrated_signal": "your_exon_sum",
                         "encode_expected_count": "bulk_RNAseq_RSEM_expected_count",
                         "encode_TPM": "bulk_RNAseq_RSEM_TPM"}).round(3))
""")

md(r"""
**Interpretation.** The all-gene correlations include zero and low-expression genes; the plots and fold differences use the positive-count subset stated above. A high Pearson correlation on raw values can be dominated by highly expressed genes, while Spearman measures whether genes have similar expression rankings. The exon sum tracks published `expected_count` closely for many genes, which is why it is a useful rough expression proxy. Both vectors come from the **same RNA-seq experiment**, so this checks agreement between two processing methods rather than validation against independently measured molecule counts. These results cover one replicate and chromosome 12 protein-coding genes, not every gene or sample.

The methods are not identical: our BigWig contains **uniquely mapped signal only**, while RSEM gene quantification can model ambiguous reads; the signal has its own normalization, and a coverage sum weights each read by how many annotated exonic bases it covers. The TPM comparison differs more because mean coverage over the **union of all annotated exons** is not RSEM's transcript-weighted effective-length correction. Large outliers are real discrepancies to investigate, not values to silently correct. For formal gene counts, use the quantification file or the read alignments. [ENCODE bulk RNA-seq output definitions](https://www.encodeproject.org/data-standards/rna-seq/long-rnas/).
""")

md(r"""
## 5. Try reading another row

1. In `regional_signal.tsv`, find the maximum `cage_plus` row. Its one-base interval is a 5′ tag position. Compare it with the GAPDH start at 6,534,517.
2. In `atac_peaks_region.tsv`, ask whether the interval contains that start. In BED notation, `start <= position < end` means it does.
3. Look at a `rna_plus` row near 6,537,765. It is coverage *inside the gene body*, not evidence of a separate transcription start site.

**Limits of this example.** We chose a strongly active locus for teaching, so the clean overlap here is not a genome-wide rule. Accessibility, initiation, and steady-state RNA can disagree. These are processed tracks from different experiments; their amplitudes have different normalizations. A missing BigWig interval is drawn at zero for visibility but is not proof of a biological absence. To compare expression between genes or conditions, use appropriate quantifications, replicates, and statistical analysis rather than summing these plotted values.

The source files and the extraction script let you replace the region and repeat the exercise. For instance, edit `REGION` in `download_data.py` and rerun it, then rebuild this notebook if you want the title and annotation updated.
""")

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python", "version": "3.10"},
})
nbf.write(nb, ROOT / "biological_data_types.ipynb")
print(ROOT / "biological_data_types.ipynb")
