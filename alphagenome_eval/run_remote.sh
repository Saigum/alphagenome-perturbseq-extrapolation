#!/usr/bin/env bash
set -euo pipefail

# Run on a Mithril NVIDIA GPU host after copying this package and jobs.jsonl.
# Interactive Hugging Face login is requested after dependencies install.
cd "$(dirname "${BASH_SOURCE[0]}")/.."
test -f runs/alphagenome/jobs.jsonl
nvidia-smi
python3 -m venv .bootstrap
.bootstrap/bin/python -m pip install --upgrade uv
.bootstrap/bin/uv python install 3.11
if [[ ! -d .venv ]]; then
  .bootstrap/bin/uv venv --python 3.11 .venv
fi
.bootstrap/bin/uv pip install --python .venv/bin/python 'jax[cuda12]' \
  'git+https://github.com/google-deepmind/alphagenome_research.git@3eecf48e58d7babbbc53525a8a0cf29a179e20a6'
.venv/bin/python -c 'import jax; assert any(d.platform == "gpu" for d in jax.devices()), jax.devices()'
if [[ "${1:-}" == "--setup-only" ]]; then
  exit 0
fi
if ! .venv/bin/python -c 'from huggingface_hub import whoami; whoami()' >/dev/null 2>&1; then
  .venv/bin/hf auth login
fi
.venv/bin/python -m alphagenome_eval.predict --manifest runs/alphagenome/jobs.jsonl \
  --output runs/alphagenome/predictions.tsv "${@}"
