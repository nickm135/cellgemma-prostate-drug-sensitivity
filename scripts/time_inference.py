"""Stage 2 timing: split one CPU inference into prefill and decoding, to project panel wall-clock.

Uses the pilot prompt for PC3 (4,139 tokens). Measures: one forward pass over the prompt (prefill), then a
greedy 32-token continuation from the prompt (decode rate per token). Same CPU, same bf16 as the panel run.
Output: results/panel/timing.json. Run in the inference venv.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate import cellgemma_io as cio  # noqa: E402
from vcprostate import cellgemma_run as crun  # noqa: E402

pilot = json.loads((ROOT / "results" / "pilot" / "pilot_predictions.json").read_text(encoding="utf-8"))
prompt = pilot["lines"]["PC3"]["prompt"]
tok, model = crun.load_model(Path(os.environ.get("CELLGEMMA_MODEL_DIR", "cellgemma-e4b")))
inputs = tok(cio.wrap_turn(prompt), return_tensors="pt", add_special_tokens=False)
n = int(inputs["input_ids"].shape[1])
res = {"n_prompt_tokens": n, "threads": torch.get_num_threads(), "cpu_count": os.cpu_count(), "torch": torch.__version__}
with torch.no_grad():
    t = time.time()
    model(**inputs, use_cache=True)
    res["prefill_s"] = time.time() - t
    t = time.time()
    out = model.generate(**inputs, max_new_tokens=1, do_sample=False)
    res["generate_1_token_s"] = time.time() - t
    t = time.time()
    out = model.generate(**inputs, max_new_tokens=33, do_sample=False)
    res["generate_33_tokens_s"] = time.time() - t
res["decode_s_per_token"] = (res["generate_33_tokens_s"] - res["generate_1_token_s"]) / 32
(ROOT / "results" / "panel").mkdir(parents=True, exist_ok=True)
(ROOT / "results" / "panel" / "timing.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
print(json.dumps(res, indent=2))
