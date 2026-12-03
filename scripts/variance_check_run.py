"""Sampling-variance check, step 1 (PROJECT.md Section 17): 5 independent samples per line for 10 compounds at 10 uM.

Runs in the inference venv on the GPU box. Same prompts, same control baseline, same decoder, same generation settings and
same batched sampler as the frozen panel run (results/panel/RUN_CONFIG.json is read and must match on every key that
affects the numbers). Only the seeds differ: seed_k = first 8 bytes of SHA-256 of
"{inchi_key}|{cell_line}|{dose_uM:.12g}|variance_rep{k}", k = 1..5, none of which is a panel seed.

Schedule: items in selection order (compound, rep 1..5, PC-3 then VCaP), 100 items cut into consecutive batches of 28 (the
panel batch size). A compound is checkpointed when its 10 items are done; reruns skip a batch whose compounds are all done.
Outputs: results/variance_check/compounds/<inchi_key>.npz (lfc[rep, line, gene], line 0 = PC-3, 1 = VCaP) and .json (texts,
seeds, token counts), results/variance_check/RUN_CONFIG.json. Nothing outside results/variance_check/ is written.
Usage: python scripts/variance_check_run.py --device cuda --model-dir ~/cellgemma-e4b --batch-size 28 --prefill-chunk 1024 [--dry-run]
"""
from __future__ import annotations

import argparse
import hashlib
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

OUT = ROOT / "results" / "variance_check"
LINES = (("PC3", "PC-3"), ("VCAP", "VCaP"))
N_REP = 5


def variance_seed(inchi_key: str, cell_line: str, dose_uM: float, rep: int) -> int:
    h = hashlib.sha256(f"{inchi_key}|{cell_line}|{dose_uM:.12g}|variance_rep{rep}".encode("utf-8")).digest()
    return int.from_bytes(h[:8], "big")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    ap.add_argument("--model-dir", required=True)
    ap.add_argument("--batch-size", type=int, default=28)
    ap.add_argument("--prefill-chunk", type=int, default=1024)
    ap.add_argument("--dry-run", action="store_true", help="build prompts and seeds only; no model")
    args = ap.parse_args()
    (OUT / "compounds").mkdir(parents=True, exist_ok=True)
    sel = json.loads((OUT / "selection.json").read_text(encoding="utf-8"))["chosen"]
    import csv
    with open(ROOT / "study" / "frozen" / "primary_panel.csv", newline="", encoding="utf-8") as f:  # structure columns only
        panel = {r["inchi_key"]: {c: r[c] for c in ("drug_name", "smiles", "common_library_uM")} for r in csv.DictReader(f)}
    base = np.load(ROOT / "results" / "baseline" / "control_baseline.npz")
    genes = [str(g) for g in base["genes"]]
    g2i = {g: i for i, g in enumerate(genes)}
    ctrl = {k: base[f"ctrl_{k}"].astype(np.float32) for k, _ in LINES}
    mean_deltas = json.loads((ROOT / "data" / "provenance" / "cellgemma_l1000_decoder" / "mean_delta_global.json").read_text(encoding="utf-8"))
    baseline = {k: cio.make_baseline(ctrl[k], mean_deltas, genes) for k, _ in LINES}
    items = []
    for n, c in enumerate(sel):
        p = panel[c["inchi_key"]]
        assert any(abs(float(x) - c["dose_uM"]) < 1e-6 for x in p["common_library_uM"].split("|"))
        for rep in range(1, N_REP + 1):
            for li, (key, label) in enumerate(LINES):
                items.append((n, rep, li, key, label, float(c["dose_uM"])))
    assert len(items) == 100
    prompts, seeds = [], []
    for n, rep, li, key, label, dose in items:
        p = panel[sel[n]["inchi_key"]]
        prompts.append(cio.build_prompt(cio.perturbation_text(p["drug_name"], p["smiles"], dose), genes, ctrl[key], baseline[key]))
        seeds.append(variance_seed(sel[n]["inchi_key"], label, dose, rep))
    panel_seeds = {cio.seed_for(c["inchi_key"], label, float(c["dose_uM"])) for c in sel for _, label in LINES}
    assert len(set(seeds)) == 100 and not (set(seeds) & panel_seeds), "seeds must be distinct and differ from the panel seeds"
    if args.dry_run:
        print("dry run ok:", len(items), "items,", len(set(seeds)), "distinct seeds, none equal to a panel seed; prompt chars", min(map(len, prompts)), max(map(len, prompts)))
        return 0
    ref = json.loads((ROOT / "results" / "panel" / "RUN_CONFIG.json").read_text(encoding="utf-8"))
    cfg = {"model": "google/cellgemma-e4b", "model_revision_listing_sha": ref["model_revision_listing_sha"], "device": args.device, "precision": "bfloat16",
           "temperature": 0.7, "max_new_tokens": 8192, "torch": torch.__version__, "decoder": "l1000", "top_k": 64, "top_p": 0.95,
           "batch_size": args.batch_size, "prefill_chunk_size": args.prefill_chunk, "sampler": ref["sampler"],
           "baseline_file": "results/baseline/control_baseline.npz", "platform": platform.platform(),
           "gpu": torch.cuda.get_device_name(0) if args.device == "cuda" else None, "analysis": "variance_check"}
    mism = [k for k in ("model", "model_revision_listing_sha", "device", "precision", "temperature", "max_new_tokens", "torch", "decoder", "top_k",
                        "top_p", "batch_size", "prefill_chunk_size", "sampler", "gpu") if ref.get(k) != cfg.get(k)]
    cfg["differs_from_panel_RUN_CONFIG"] = {k: {"panel": ref.get(k), "this_run": cfg.get(k)} for k in mism}
    print("config differences from the panel run:", cfg["differs_from_panel_RUN_CONFIG"] or "none", flush=True)
    cfg_path = OUT / "RUN_CONFIG.json"
    if cfg_path.exists():
        old = json.loads(cfg_path.read_text(encoding="utf-8"))
        if any(old.get(k) != cfg[k] for k in ("device", "precision", "torch", "batch_size", "prefill_chunk_size", "gpu")):
            raise SystemExit("RUN_CONFIG mismatch on a resumed run")
    else:
        cfg_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    decoder, _ = crun.load_decoder(Path(args.model_dir), "l1000")
    tok, model = crun.load_model(Path(args.model_dir), args.device)
    pending: dict[int, dict] = {}
    t_start = time.time()
    for b0 in range(0, len(items), args.batch_size):
        idx = list(range(b0, min(b0 + args.batch_size, len(items))))
        if all((OUT / "compounds" / f"{sel[items[i][0]]['inchi_key']}.npz").exists() for i in idx):
            continue
        t1 = time.time()
        gens = crun.generate_batch(tok, model, [cio.wrap_turn(prompts[i]) for i in idx], [seeds[i] for i in idx],
                                   prefill_chunk_size=args.prefill_chunk)
        sec = time.time() - t1
        for i, (text, n_prompt, n_new) in zip(idx, gens):
            n, rep, li, key, label, dose = items[i]
            ik = sel[n]["inchi_key"]
            if (OUT / "compounds" / f"{ik}.npz").exists():
                continue
            st = pending.setdefault(n, {"lfc": np.full((N_REP, 2, len(genes)), np.nan, dtype=np.float32), "records": [], "count": 0})
            up, down = cio.parse_genes(text, g2i)
            feats, cvals, idxs = cio.decoder_inputs(up, down, g2i, baseline[key])
            _, l = cio.assemble(baseline[key], ctrl[key], idxs, crun.decode(decoder, feats, cvals))
            st["lfc"][rep - 1, li] = l
            st["count"] += 1
            st["records"].append({"rep": rep, "cell_line": label, "dose_uM": dose, "seed": int(seeds[i]), "n_prompt_tokens": n_prompt,
                                  "n_new_tokens": n_new, "n_up": len(up), "n_down": len(down), "unparsable": not (up or down),
                                  "hit_max_new_tokens": n_new >= 8192, "batch_seconds": sec, "batch_n": len(idx), "text": text})
            if st["count"] == 2 * N_REP:
                if not np.isfinite(st["lfc"]).all():
                    raise SystemExit(f"non-finite LFC for {ik}; checkpoint not written")
                (OUT / "compounds" / f"{ik}.json").write_text(json.dumps({"inchi_key": ik, "drug_name": sel[n]["drug_name"], "dose_uM": dose,
                                                                           "records": st["records"], "cfg": cfg}), encoding="utf-8")
                tmp = OUT / "compounds" / f"{ik}.tmp.npz"
                np.savez_compressed(tmp, lfc=st["lfc"], dose_uM=np.array(dose))
                os.replace(tmp, OUT / "compounds" / f"{ik}.npz")
                del pending[n]
                print(f"{sel[n]['drug_name']} complete ({time.time() - t_start:.0f}s elapsed)", flush=True)
        print(f"batch {b0 // args.batch_size + 1}/{-(-len(items) // args.batch_size)}: {len(idx)} samples, max {max(g[2] for g in gens)} tokens, {sec:.0f}s", flush=True)
    print("checkpoints:", len(list((OUT / "compounds").glob("*.npz"))))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
