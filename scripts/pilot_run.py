"""Pilot step 4: run CellGemma and the l1000 decoder for the pilot compound in PC3 and VCaP.

Runs in the inference venv (<local path>). CPU, bf16, one seeded
sample per (compound, line, concentration). Writes results/pilot/pilot_predictions.npz and
results/pilot/pilot_predictions.json (generated text, token counts, timings, seeds, model revision).
Reads only the structure columns of the panel (name, SMILES), never the AUC columns.
"""
from __future__ import annotations

import os
import csv
import json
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
OUT = ROOT / "results" / "pilot"
LABEL = {"PC3": "PC-3", "VCAP": "VCaP"}  # frozen cell-line labels


def panel_structure(inchi_key: str) -> tuple[str, str]:
    with open(ROOT / "study" / "frozen" / "primary_panel.csv", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["inchi_key"] == inchi_key:
                return row["drug_name"], row["smiles"]
    raise SystemExit("pilot compound not in panel")


def main() -> int:
    torch.set_num_threads(torch.get_num_threads())
    sel = json.loads((OUT / "pilot_selection.json").read_text(encoding="utf-8"))["selected"]
    prep = np.load(OUT / "pilot_prepared.npz")
    genes = [str(g) for g in prep["genes"]]
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    name, smiles = panel_structure(sel["inchi_key"])
    dose = float(sel["pert_idose"].split()[0])  # LINCS dose label like "10 uM"
    decoder, mean_deltas = crun.load_decoder(MODEL_DIR, "l1000")
    t0 = time.time()
    tok, model = crun.load_model(MODEL_DIR)
    load_s = time.time() - t0
    rev = json.loads((ROOT / "data" / "provenance" / "cellgemma_hf_card" / "hf_api_model_listing.json").read_text(encoding="utf-8"))["sha"]
    res = {"compound": name, "inchi_key": sel["inchi_key"], "dose_uM": dose, "model": "google/cellgemma-e4b", "model_revision_listing_sha": rev,
           "device": "cpu", "precision": "bfloat16", "torch": torch.__version__, "platform": platform.platform(), "model_load_s": load_s, "lines": {}}
    arrays = {"genes": np.array(genes)}
    for line in ("PC3", "VCAP"):
        ctrl = prep[f"ctrl_{line}"].astype(np.float32)
        baseline = cio.make_baseline(ctrl, mean_deltas, genes)
        prompt = cio.build_prompt(cio.perturbation_text(name, smiles, dose), genes, ctrl, baseline)
        seed = cio.seed_for(sel["inchi_key"], LABEL[line], dose)
        t1 = time.time()
        text, n_prompt, n_new = crun.generate(tok, model, cio.wrap_turn(prompt), seed)
        gen_s = time.time() - t1
        up, down = cio.parse_genes(text, gene_to_idx)
        feats, cvals, idxs = cio.decoder_inputs(up, down, gene_to_idx, baseline)
        deltas = crun.decode(decoder, feats, cvals)
        expr, lfc = cio.assemble(baseline, ctrl, idxs, deltas)
        arrays[f"pred_expr_{line}"], arrays[f"pred_lfc_{line}"], arrays[f"baseline_{line}"] = expr, lfc, baseline
        res["lines"][line] = {"seed": int(seed), "n_prompt_tokens": n_prompt, "n_new_tokens": n_new, "generate_s": gen_s,
                              "n_up_parsed": len(up), "n_down_parsed": len(down), "n_tokens_with_sign": sum(t[:1] in "+-" for t in text.split()),
                              "finite": bool(np.isfinite(expr).all() and np.isfinite(lfc).all()), "prompt": prompt, "generated_text": text}
        print(line, {k: v for k, v in res["lines"][line].items() if k not in ("prompt", "generated_text")}, flush=True)
    np.savez_compressed(OUT / "pilot_predictions.npz", **arrays)
    (OUT / "pilot_predictions.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
