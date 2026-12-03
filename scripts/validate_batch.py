"""Check the per-row-seeded batch generator against `model.generate` before it is used for the panel.

Test 1 (exactness): one sample of the first panel compound, `generate` (unbatched, global seed) versus
`generate_batch` with batch size 1 and the same seed. Texts must be identical.
Test 2 (batch effect): the same compound's full dose-by-line grid as one batch; reports time, peak GPU memory and
whether row 0 equals its unbatched text (it may differ in the last bits; it is information, not a pass/fail).
Writes results/panel/validate_batch.json. Nothing here is a panel result and nothing is written to results/panel/compounds.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate import cellgemma_io as cio  # noqa: E402
from vcprostate import cellgemma_run as crun  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-dir", required=True)
    ap.add_argument("--batch", type=int, default=14)
    ap.add_argument("--prefill-chunk", type=int, default=None)
    ap.add_argument("--skip-test1", action="store_true", help="skip test 1 (already passed, results/panel/validate_batch_test1.json)")
    args = ap.parse_args()
    base = np.load(ROOT / "results" / "baseline" / "control_baseline.npz")
    genes = [str(g) for g in base["genes"]]
    ctrl = {k: base[f"ctrl_{k}"].astype(np.float32) for k in ("PC3", "VCAP")}
    _, md = crun.load_decoder(Path(args.model_dir), "l1000")
    baseline = {k: cio.make_baseline(ctrl[k], md, genes) for k in ctrl}
    tok, model = crun.load_model(Path(args.model_dir), "cuda")
    c = next(csv.DictReader(open(ROOT / "study" / "frozen" / "primary_panel.csv", newline="", encoding="utf-8")))
    doses = [float(x) for x in c["common_library_uM"].split("|")]
    items = [(d, lab, key) for d in doses for key, lab in (("PC3", "PC-3"), ("VCAP", "VCaP"))]
    prompts = [cio.wrap_turn(cio.build_prompt(cio.perturbation_text(c["drug_name"], c["smiles"], d), genes, ctrl[k], baseline[k])) for d, _, k in items]
    seeds = [cio.seed_for(c["inchi_key"], lab, d) for d, lab, _ in items]
    rep = {"compound": c["drug_name"], "n_items": len(items)}
    if args.skip_test1:
        a = None
    else:
        t = time.time(); a = crun.generate(tok, model, prompts[0], seeds[0]); rep["unbatched_s"] = time.time() - t
        t = time.time(); b = crun.generate_batch(tok, model, [prompts[0]], [seeds[0]])[0]; rep["batch1_s"] = time.time() - t
        rep["test1_batch1_text_identical_to_generate"] = a[0] == b[0]
        rep["test1_tokens"] = [a[2], b[2]]
    print(rep, flush=True)
    torch.cuda.reset_peak_memory_stats()
    t = time.time(); r = crun.generate_batch(tok, model, prompts[: args.batch], seeds[: args.batch], prefill_chunk_size=args.prefill_chunk); rep["batch_s"] = time.time() - t
    rep["batch_size"] = len(r)
    rep["batch_new_tokens"] = [x[2] for x in r]
    rep["batch_prompt_tokens"] = [x[1] for x in r]
    rep["peak_torch_allocated_GiB"] = torch.cuda.max_memory_allocated() / 2**30
    rep["peak_torch_reserved_GiB"] = torch.cuda.max_memory_reserved() / 2**30
    if a is not None:
        rep["test2_row0_identical_to_unbatched"] = r[0][0] == a[0]
        rep["test2_row0_tokens"] = [a[2], r[0][2]]
    rep["test2_row0_tokens_batched"] = r[0][2]
    print(json.dumps(rep, indent=2), flush=True)
    (ROOT / "results" / "panel" / f"validate_batch_b{args.batch}_c{args.prefill_chunk}.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
