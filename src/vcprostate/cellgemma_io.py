"""Pure prompt, parsing and decoder-feature logic for CellGemma, copied from the model card's reference
code (data/provenance/cellgemma_hf_card/README.md, "Getting Started" step 2) so the wording, ranking and
feature layout match the released usage exactly. numpy only; no torch here (see cellgemma_run.py).
"""
from __future__ import annotations

import hashlib

import numpy as np

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

TASK_ONEHOT = [0.0] * 7 + [1.0]  # mean_global residual task (model card)


def format_conc(conc_uM: float) -> str:
    """Concentration text. The card example is '0.5 uM'; 6 significant digits, no trailing zeros."""
    return f"{float(conc_uM):.6g}"


def perturbation_text(drug_name: str, smiles: str, conc_uM: float) -> str:
    return f"Drug name: {drug_name}\nDrug SMILES: {smiles}\nConcentration: {format_conc(conc_uM)} uM"


def top_genes(v: np.ndarray, genes: list[str], k: int = 1000) -> str:
    """Top-k genes with value above zero, highest first, space-joined (model card)."""
    ranked = [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0]
    return " ".join(ranked[:k])


def build_prompt(perturbation: str, genes: list[str], ctrl_expr: np.ndarray, baseline: np.ndarray) -> str:
    return (
        f"{PREAMBLE}\n\n{perturbation}\n\n"
        f"Source: {top_genes(ctrl_expr, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def wrap_turn(prompt: str) -> str:
    """Gemma 4 turn format; tokenise with add_special_tokens=False."""
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def make_baseline(ctrl_expr: np.ndarray, mean_deltas: dict[str, float], genes: list[str]) -> np.ndarray:
    md = {k.upper(): float(v) for k, v in mean_deltas.items()}
    mean_vec = np.array([md[g] for g in genes], dtype=np.float32)
    return np.maximum(0.0, ctrl_expr.astype(np.float32) + mean_vec)


def parse_genes(text: str, gene_to_idx: dict[str, int]) -> tuple[list[str], list[str]]:
    tokens = text.split()
    up = [t[1:].upper() for t in tokens if t.startswith("+")]
    down = [t[1:].upper() for t in tokens if t.startswith("-")]
    return [g for g in up if g in gene_to_idx], [g for g in down if g in gene_to_idx]


def decoder_inputs(up: list[str], down: list[str], gene_to_idx: dict[str, int], baseline: np.ndarray):
    """Feature rows [is_up, rank, len(up), len(down)] + task one-hot, the control value, and gene indices."""
    feats, ctrl_vals, idxs = [], [], []
    for is_up, g_list in ((1.0, up), (0.0, down)):
        for rank, g in enumerate(g_list):
            idx = gene_to_idx[g]
            feats.append([is_up, float(rank), float(len(up)), float(len(down))] + TASK_ONEHOT)
            ctrl_vals.append(float(baseline[idx]))
            idxs.append(idx)
    return feats, ctrl_vals, idxs


def assemble(baseline: np.ndarray, ctrl_expr: np.ndarray, idxs: list[int], deltas: np.ndarray):
    """Predicted expression and LFC (predicted expression minus control expression), as in the card."""
    residual = np.zeros_like(baseline)
    if len(idxs):
        residual[idxs] = np.asarray(deltas, dtype=baseline.dtype).reshape(-1)
    expr = baseline + residual
    return expr, expr - ctrl_expr


def seed_for(inchi_key: str, cell_line: str, dose_uM: float) -> int:
    """First 8 bytes of SHA-256 of '{inchi_key}|{cell_line}|{dose_uM:.12g}', as an integer (PROJECT.md Section 3)."""
    h = hashlib.sha256(f"{inchi_key}|{cell_line}|{dose_uM:.12g}".encode("utf-8")).digest()
    return int.from_bytes(h[:8], "big")
