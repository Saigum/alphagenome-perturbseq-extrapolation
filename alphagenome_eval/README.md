# AlphaGenome versus Replogle K562 local expression

This code tests whether a **one-base coding deletion** changes AlphaGenome's
predicted K562 polyA RNA-seq signal at genes in the same 1,048,576-bp genomic
window, then compares those changes with observed Replogle K562 CRISPRi
pseudobulk UMI changes. It uses the public `google/alphagenome-fold-0` Hugging
Face checkpoint with the official `alphagenome_research` JAX implementation.

## Interpretation

The comparison is exploratory, **not a valid estimate of AlphaGenome's CRISPR
knockout accuracy**. The Replogle perturbations are CRISPRi, which reduce
transcription of the targeted gene. A one-base coding deletion can cause a
frameshift, but does not guarantee a premature stop, RNA decay, or loss of
protein; it usually leaves the promoter intact. AlphaGenome predicts from DNA
sequence in a local window and cannot simulate protein depletion, feedback,
or distant *trans* responses. A random indel has not been matched to the
actual guide RNA or experimentally verified edit. Local non-target gene
effects may therefore be tiny even where CRISPRi has a strong effect.

The observed data are **mean UMI per cell for each perturbation group**, not
bulk sequencing libraries. We normalize each group and the cell-weighted mean
of core controls to counts per million (CPM). The predicted track is a
continuous, model-normalized 1-bp signal, not read or UMI counts. Its sum over
the union of a gene's annotated exons is an expression proxy. Dividing by
exonic length gives the mean signal used for log fold changes. Signal units
and observed CPM are never treated as directly interchangeable.

Inputs:

- `data/replogle_k562/K562_gwps_qc25_raw.h5ad` (groups with at least 25 cells)
- `data/source/ENCFF824ZKD.gtf.gz` (GRCh38 GENCODE v24 gene/exon/CDS)
- Official AlphaGenome GRCh38.p13 FASTA, loaded by the model

Only perturbation rows flagged `paper_strong_approx` and protein-coding targets
with a usable early CDS are planned. The paper-strong flag is an approximation
from local QC fields, not an exact reproduction of the paper's full selection.
For each selected row, a seeded base is chosen inside an early coding exon,
more than 10 bp from its boundaries. Genes must be **fully contained** in the
1 MiB window and measured in the Replogle matrix. Every gene uses the union of
all annotated exons; overlapping exons are counted once. Predictions use the
K562 `EFO:0002067 polyA plus RNA-seq` track on the gene's strand. This track
is related to, but does not match, the 10x 3-prime assay.

## Prepare locally

Use the existing environment:

```bash
source ~/envs/meshgen/bin/activate
python -m alphagenome_eval.prepare --limit 2 \
  --output runs/alphagenome/pilot_jobs.jsonl
python -m unittest discover -s tests -p 'test_alphagenome_eval.py'
```

The existing `runs/alphagenome/jobs.jsonl` contains 1,813 eligible jobs and
15,657 local gene/perturbation pairs. The existing
`runs/alphagenome/pilot_jobs.jsonl` has two jobs. To replan the full set, omit
`--limit` and use `--output runs/alphagenome/jobs.jsonl`. Running a
large batch will take substantial GPU time and produce repeated overlapping
windows for different perturbations.

## Mithril GPU run

The key in `mithril.api-key` is read directly by the CLI. The project ID is in
`proj_id.txt`. Do not paste the key into a terminal command, log, or notebook.

```bash
python -m alphagenome_eval.mithril projects
python -m alphagenome_eval.mithril availability
python -m alphagenome_eval.mithril register-ssh-key \
  --project proj_YOUR_PROJECT --name alphagenome-access \
  --public-key-file ~/.ssh/id_ed25519_sysbio.pub
python -m alphagenome_eval.mithril launch \
  --project proj_YOUR_PROJECT --region YOUR_REGION \
  --instance-type it_YOUR_GPU_TYPE --limit-price '$YOUR_HOURLY_CAP' \
  --ssh-key-fid ssh_YOUR_KEY
python -m alphagenome_eval.mithril instances --project proj_YOUR_PROJECT
```

Choose a GPU with at least H100-class memory if available, as recommended by
the official model README. Mithril availability and prices must be checked
live. The `launch` command places a spot bid with one GPU instance and no
startup script; the worker is started after SSH access so no Hugging Face token
is embedded in instance metadata. An existing SSH key FID can be passed
without registering a new key.

Once `instances` shows a running instance and `ssh_destination`, connect with
the private key corresponding to the registered public key. Copy the package,
script, and manifest to a directory on the instance. For example, from this
project directory, where `DEST` is the exact SSH destination returned by
Mithril:

```bash
ssh -i ~/.ssh/id_ed25519_sysbio "$DEST" 'mkdir -p ~/genomic_data/runs/alphagenome'
scp -i ~/.ssh/id_ed25519_sysbio -r alphagenome_eval \
  "$DEST:~/genomic_data/"
scp -i ~/.ssh/id_ed25519_sysbio runs/alphagenome/jobs.jsonl \
  "$DEST:~/genomic_data/runs/alphagenome/"
ssh -i ~/.ssh/id_ed25519_sysbio "$DEST"
```

On the instance, run the setup and worker. It prompts for an interactive
Hugging Face login if needed (you must have accepted the model terms):

```bash
cd ~/genomic_data
bash alphagenome_eval/run_remote.sh --max-jobs 2
```

The shell script installs Python 3.11, CUDA 12 JAX, and official model code
at commit `3eecf48e58d7babbbc53525a8a0cf29a179e20a6` into
local environments, checks that JAX sees a GPU, loads the checkpoint, and
writes `runs/alphagenome/predictions.tsv`. The first run downloads large model
weights. It can be resumed; completed job IDs are skipped. Run without
`--max-jobs` for the whole manifest. Transfer predictions back with `scp`,
then cancel the bid to stop further charges:

```bash
scp -i ~/.ssh/id_ed25519_sysbio \
  "$DEST:~/genomic_data/runs/alphagenome/predictions.tsv" \
  runs/alphagenome/
python -m alphagenome_eval.mithril cancel-bid bid_YOUR_BID
```

## Score locally

```bash
source ~/envs/meshgen/bin/activate
python -m alphagenome_eval.score \
  --input runs/alphagenome/predictions.tsv \
  --output-dir runs/alphagenome
```

`comparison.tsv` has one row per local gene and perturbation; `metrics.json`
reports Pearson and Spearman correlations of predicted and observed log2 fold
changes, mean absolute error against both the predictions and a zero-effect
baseline, and direction accuracy for observed changes of
at least 0.25 log2. Target genes and non-target local genes are scored
separately. `effect_scatter.png` shows both groups. Correlation is undefined when a group has fewer than three pairs
or either vector is constant. These pairs share perturbations and genomic
regions, so the metrics are descriptive rather than independent-sample
confidence estimates. The pseudocounts are explicit CLI options.

## Sources

- [AlphaGenome research implementation](https://github.com/google-deepmind/alphagenome_research)
- [AlphaGenome fold-0 checkpoint](https://huggingface.co/google/alphagenome-fold-0)
- [Mithril Compute API quickstart](https://docs.mithril.ai/compute-api/api-overview-and-quickstart)
- [Replogle paper methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/)
