"""Stage 2: run the frozen panel with CellGemma, one checkpoint file per compound.

Runs in the inference venv. For every compound of study/frozen/primary_panel.csv (file order), every line
(PC-3, VCaP) and every shared GDSC library concentration (`common_library_uM`), build the prompt from the
19-project control baseline (results/baseline/control_baseline.npz), generate one seeded sample (CPU, bf16,
temperature 0.7, max_new_tokens 8192), decode with the l1000 ExpressionDecoder and store the LFC vector.

Checkpoint: results/panel/compounds/<inchi_key>.npz (+ .json) written atomically after each compound; reruns
skip finished compounds, so a crash loses at most the compound in progress. results/panel/RUN_CONFIG.json
fixes device, precision and software; a resumed run must match it. The panel file's AUC columns are never read.

Usage: python scripts/panel_run.py [--max-compounds N]
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from vcprostate import cellgemma_io as cio  # noqa: E402
from vcprostate import cellgemma_run as crun  # noqa: E402

MODEL_DIR = Path(os.environ.get("CELLGEMMA_MODEL_DIR", "cellgemma-e4b"))
OUT = ROOT / "results" / "panel"
LINES = (("PC3", "PC-3"), ("VCAP", "VCaP"))  # (baseline key, frozen label)
STRUCT_COLS = ("drug_id", "drug_name", "inchi_key", "smiles", "common_library_uM")


def read_panel() -> list[dict]:
    with open(ROOT / "study" / "frozen" / "primary_panel.csv", newline="", encoding="utf-8") as f:
        return [{c: row[c] for c in STRUCT_COLS} for row in csv.DictReader(f)]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-compounds", type=int, default=None)
    ap.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    ap.add_argument("--model-dir", default=str(MODEL_DIR))
    ap.add_argument("--prefill-chunk", type=int, default=None, help="prefill memory bound only; does not change sampling")
    ap.add_argument("--batch-size", type=int, default=1, help="samples generated together; each row keeps its own seeded generator")
    args = ap.parse_args()
    (OUT / "compounds").mkdir(parents=True, exist_ok=True)
    rev = json.loads((ROOT / "data" / "provenance" / "cellgemma_hf_card" / "hf_api_model_listing.json").read_text(encoding="utf-8"))["sha"]
    cfg = {"model": "google/cellgemma-e4b", "model_revision_listing_sha": rev, "device": args.device, "precision": "bfloat16",
           "temperature": 0.7, "max_new_tokens": 8192, "torch": torch.__version__, "decoder": "l1000",
           "top_k": 64, "top_p": 0.95, "batch_size": args.batch_size, "prefill_chunk_size": args.prefill_chunk,
           "sampler": "model.generate" if args.batch_size == 1 else "per-row seeded generators (crun.generate_batch), left-padded batches",
           "baseline_file": "results/baseline/control_baseline.npz", "platform": platform.platform(),
           "gpu": (torch.cuda.get_device_name(0) if args.device == "cuda" else None)}
    cfg_path = OUT / "RUN_CONFIG.json"
    if cfg_path.exists():
        old = json.loads(cfg_path.read_text(encoding="utf-8"))
        keys = ("model", "model_revision_listing_sha", "device", "precision", "temperature", "max_new_tokens", "torch", "decoder", "batch_size", "sampler", "prefill_chunk_size")
        if any(old.get(k) != cfg[k] for k in keys):
            raise SystemExit("RUN_CONFIG mismatch: one device type, one precision, one software stack per panel run")
    else:
        cfg_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")

    base = np.load(ROOT / "results" / "baseline" / "control_baseline.npz")
    genes = [str(g) for g in base["genes"]]
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    decoder, mean_deltas = crun.load_decoder(Path(args.model_dir), "l1000")
    ctrl = {k: base[f"ctrl_{k}"].astype(np.float32) for k, _ in LINES}
    baseline = {k: cio.make_baseline(ctrl[k], mean_deltas, genes) for k, _ in LINES}
    tok, model = crun.load_model(Path(args.model_dir), args.device)
    panel = read_panel()
    # Fixed global schedule: every (compound, concentration, line) item in panel file order (dose-major, PC-3 then VCaP),
    # cut into consecutive batches of --batch-size items regardless of what is already finished, so a batch's composition
    # (and hence its numerics) never depends on where a run was resumed. A compound is checkpointed as soon as all of
    # its items are done; a batch is skipped on resume only if every compound in it already has its checkpoint.
    items = []
    for n, c in enumerate(panel):
        doses = [float(x) for x in c["common_library_uM"].split("|")]
        for di, dose in enumerate(doses):
            for li, (key, label) in enumerate(LINES):
                items.append((n, di, dose, li, key, label))
    need = {n: len(c["common_library_uM"].split("|")) * len(LINES) for n, c in enumerate(panel)}
    pending: dict[int, dict] = {}
    done = 0
    t_start = time.time()
    for b0 in range(0, len(items), args.batch_size):
        chunk = items[b0:b0 + args.batch_size]
        todo = [it for it in chunk if not (OUT / "compounds" / f"{panel[it[0]]['inchi_key']}.npz").exists()]
        if not todo:
            continue
        if args.max_compounds is not None and done >= args.max_compounds:
            break
        prompts, seeds = [], []
        for n, di, dose, li, key, label in chunk:
            c = panel[n]
            prompts.append(cio.build_prompt(cio.perturbation_text(c["drug_name"], c["smiles"], dose), genes, ctrl[key], baseline[key]))
            seeds.append(cio.seed_for(c["inchi_key"], label, dose))
        t1 = time.time()
        if args.batch_size == 1:
            gens = [crun.generate(tok, model, cio.wrap_turn(prompts[0]), seeds[0])]
        else:
            gens = crun.generate_batch(tok, model, [cio.wrap_turn(p) for p in prompts], seeds, prefill_chunk_size=args.prefill_chunk)
        sec = time.time() - t1
        for (n, di, dose, li, key, label), seed, (text, n_prompt, n_new) in zip(chunk, seeds, gens):
            c = panel[n]
            ik = c["inchi_key"]
            if (OUT / "compounds" / f"{ik}.npz").exists():
                continue  # finished in an earlier run; its stored checkpoint stands
            st = pending.setdefault(n, {"lfc": np.full((need[n] // len(LINES), len(LINES), len(genes)), np.nan, dtype=np.float32),
                                        "records": [], "count": 0, "t0": t1})
            up, down = cio.parse_genes(text, gene_to_idx)
            feats, cvals, idxs = cio.decoder_inputs(up, down, gene_to_idx, baseline[key])
            deltas = crun.decode(decoder, feats, cvals)
            _, l = cio.assemble(baseline[key], ctrl[key], idxs, deltas)
            st["lfc"][di, li] = l
            st["count"] += 1
            st["records"].append({"dose_uM": dose, "cell_line": label, "seed": int(seed), "n_prompt_tokens": n_prompt,
                                  "n_new_tokens": n_new, "n_up": len(up), "n_down": len(down),
                                  "unparsable": not (up or down), "hit_max_new_tokens": n_new >= 8192, "batch_seconds": sec,
                                  "batch_n": len(chunk), "text": text})
            if st["count"] == need[n]:
                if not np.isfinite(st["lfc"]).all():
                    raise SystemExit(f"non-finite LFC for {ik}; checkpoint not written")
                doses = [float(x) for x in c["common_library_uM"].split("|")]
                meta = {"inchi_key": ik, "drug_name": c["drug_name"], "doses_uM": doses, "records": st["records"], "cfg": cfg,
                        "seconds_since_first_batch": time.time() - st["t0"]}
                (OUT / "compounds" / f"{ik}.json").write_text(json.dumps(meta), encoding="utf-8")
                tmp = OUT / "compounds" / f"{ik}.tmp.npz"
                np.savez_compressed(tmp, lfc=st["lfc"], doses_uM=np.array(doses))
                os.replace(tmp, OUT / "compounds" / f"{ik}.npz")  # the .npz appearing marks the compound complete
                del pending[n]
                done += 1
                print(f"[{n + 1}/{len(panel)}] {c['drug_name']} complete ({done} this run, {time.time() - t_start:.0f}s elapsed)", flush=True)
        print(f"batch {b0 // args.batch_size + 1}/{-(-len(items) // args.batch_size)}: {len(chunk)} samples, max {max(g[2] for g in gens)} tokens, {sec:.0f}s", flush=True)
    print("compounds completed this run:", done, "total checkpoints:", len(list((OUT / 'compounds').glob('*.npz'))) )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
