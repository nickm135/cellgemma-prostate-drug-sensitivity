#!/usr/bin/env bash
# Run on the rented GPU box, from the repo root, after the repo files are copied over.
# Usage: bash scripts/gpu_box_setup.sh setup     (venv, pinned packages, weights download, sha256 check, GPU check)
#        bash scripts/gpu_box_setup.sh time      (one compound, timed; nothing else)
#        bash scripts/gpu_box_setup.sh run       (full frozen panel in the background; resumable)
set -euo pipefail
VENV="$HOME/cg"; MODEL="$HOME/cellgemma-e4b"
case "${1:-}" in
setup)
  nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv
  python3 -m venv "$VENV"; source "$VENV/bin/activate"
  pip install --upgrade pip
  pip install torch==2.15.0 --index-url https://download.pytorch.org/whl/cu132   # cu128 has no 2.15.0; driver 595 supports CUDA 13.2
  pip install transformers==5.25.0 accelerate==1.16.0 safetensors==0.8.0 huggingface_hub==2.5.0 numpy==2.4.6 hf-xet==1.8.0
  hf download google/cellgemma-e4b --local-dir "$MODEL"
  python scripts/verify_weights.py "$MODEL"
  python -c "import torch;print('torch',torch.__version__,'cuda',torch.cuda.is_available(),torch.cuda.get_device_name(0),torch.cuda.is_bf16_supported())"
  ;;
time)
  source "$VENV/bin/activate"
  time python scripts/panel_run.py --device cuda --model-dir "$MODEL" --max-compounds 1 2>&1 | tee results/panel/first_compound_timing.log
  ;;
run)
  source "$VENV/bin/activate"
  nohup python scripts/panel_run.py --device cuda --model-dir "$MODEL" > results/panel/panel_run.log 2>&1 &
  echo "started pid $!"
  ;;
*) echo "usage: $0 setup|time|run"; exit 2;;
esac
