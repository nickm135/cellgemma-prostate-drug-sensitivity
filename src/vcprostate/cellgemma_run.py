"""Torch side of the CellGemma pipeline: the ExpressionDecoder (verbatim from the model card), model and
decoder loading from a local directory, and seeded generation. Run in the inference venv
(<local path>). One device type (CPU) and one precision (bf16) for every inference.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import safetensors.torch
import torch
from torch import nn


class ExpressionDecoder(nn.Module):
    """MLP decoder that predicts the expression change relative to baseline (model card, verbatim logic)."""

    def __init__(self, input_dim, hidden_dims, max_exp_arg=88.0):
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers, d = [self.bn0], input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features, control_expression):
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_decoder(model_dir: Path, name: str = "l1000"):
    d = Path(model_dir) / "decoders" / name
    cfg = json.loads((d / "config.json").read_text(encoding="utf-8"))
    dec = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    dec.load_state_dict(safetensors.torch.load_file(str(d / "model.safetensors")))
    mean_deltas = json.loads((d / "mean_delta_global.json").read_text(encoding="utf-8"))
    return dec.eval(), mean_deltas


def load_model(model_dir: Path, device: str = "cpu"):
    """bf16 on one device ("cpu" or "cuda"). A panel run uses one device type throughout (CLAUDE.md rule 2)."""
    from transformers import AutoModelForCausalLM, AutoTokenizer

    tok = AutoTokenizer.from_pretrained(str(model_dir))
    model = AutoModelForCausalLM.from_pretrained(str(model_dir), dtype=torch.bfloat16).eval().to(device)
    return tok, model


def generate(tok, model, prompt_wrapped: str, seed: int, temperature: float = 0.7, max_new_tokens: int = 8192):
    """One seeded sample. Returns (text, n_prompt_tokens, n_new_tokens)."""
    inputs = tok(prompt_wrapped, return_tensors="pt", add_special_tokens=False).to(model.device)
    eot_id = tok.convert_tokens_to_ids("<turn|>")
    torch.manual_seed(seed % (2**63))
    with torch.no_grad():
        out = model.generate(
            **inputs,
            max_new_tokens=max_new_tokens,
            do_sample=True,
            temperature=temperature,
            pad_token_id=tok.pad_token_id,
            eos_token_id=[tok.eos_token_id, eot_id],
        )
    n_prompt = int(inputs["input_ids"].shape[1])
    new = out[0, n_prompt:]
    return tok.decode(new, skip_special_tokens=True).strip(), n_prompt, int(new.shape[0])


def decode(decoder, feats, ctrl_vals) -> np.ndarray:
    if not len(feats):
        return np.zeros(0, dtype=np.float32)
    with torch.no_grad():
        out = decoder(torch.tensor(feats), torch.tensor(ctrl_vals, dtype=torch.float32))
    return out.cpu().numpy().reshape(-1)


def generate_batch(tok, model, prompts_wrapped: list[str], seeds: list[int], temperature: float = 0.7, top_k: int = 64,
                   top_p: float = 0.95, max_new_tokens: int = 8192, prefill_chunk_size: int | None = None):
    """A batch of seeded samples, one random generator per row, so a row's random draws do not depend on its batch.

    Sampling is exactly the model card's: temperature, then top-k, then top-p (the Hub generation_config values 64 and
    0.95, applied by `model.generate` in `generate`), then a multinomial draw. Here the same transformers warpers are
    applied row by row and the draw uses that row's `torch.Generator(seed)`; `model.generate` is then run greedily on the
    resulting one-hot scores. At batch size 1 this reproduces `generate` for the same seed (tested). Batches are
    left-padded, so a row's numerics can differ in the last bits from its unbatched run.
    `prefill_chunk_size` only bounds prefill memory (the prompt is fed in chunks); sampling is untouched.
    Returns [(text, n_prompt_tokens, n_new_tokens)] in input order.
    """
    from transformers import LogitsProcessor, LogitsProcessorList
    from transformers.generation.logits_process import TemperatureLogitsWarper, TopKLogitsWarper, TopPLogitsWarper

    warpers = [TemperatureLogitsWarper(temperature), TopKLogitsWarper(top_k), TopPLogitsWarper(top_p)]
    gens = [torch.Generator(device=model.device).manual_seed(int(s) % (2**63)) for s in seeds]

    class PerRowSampler(LogitsProcessor):
        def __call__(self, input_ids, scores):
            out = torch.full_like(scores, float("-inf"))
            for i in range(scores.shape[0]):
                s = scores[i:i + 1]
                for w in warpers:
                    s = w(input_ids[i:i + 1], s)
                probs = torch.softmax(s, dim=-1)
                out[i, torch.multinomial(probs, num_samples=1, generator=gens[i])[0, 0]] = 0.0
            return out

    old_side = tok.padding_side
    tok.padding_side = "left"
    try:
        inputs = tok(prompts_wrapped, return_tensors="pt", add_special_tokens=False, padding=True).to(model.device)
    finally:
        tok.padding_side = old_side
    eot_id = tok.convert_tokens_to_ids("<turn|>")
    eos_ids = [tok.eos_token_id, eot_id]
    with torch.no_grad():
        out = model.generate(
            **inputs,
            max_new_tokens=max_new_tokens,
            do_sample=False,
            temperature=None, top_k=None, top_p=None,
            logits_processor=LogitsProcessorList([PerRowSampler()]),
            pad_token_id=tok.pad_token_id,
            eos_token_id=eos_ids,
            **({"prefill_chunk_size": prefill_chunk_size} if prefill_chunk_size else {}),
        )
    n_in = int(inputs["input_ids"].shape[1])
    n_prompt = inputs["attention_mask"].sum(dim=1).tolist()
    res = []
    for i in range(len(prompts_wrapped)):
        new = out[i, n_in:].tolist()
        for j, t in enumerate(new):
            if t in eos_ids:
                new = new[: j + 1]
                break
        res.append((tok.decode(new, skip_special_tokens=True).strip(), int(n_prompt[i]), len(new)))
    return res
