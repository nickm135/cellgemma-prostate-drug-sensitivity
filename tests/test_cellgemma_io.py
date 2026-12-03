"""Unit tests for the prompt, parsing and feature logic (model-card behaviour) on small fixtures."""
import os
import hashlib

import numpy as np
import pytest

from vcprostate import cellgemma_io as cio

GENES = ["A", "B", "C", "D", "E"]


def test_top_genes_ranks_descending_and_drops_nonpositive():
    v = np.array([1.0, 5.0, 0.0, 3.0, -1.0])
    assert cio.top_genes(v, GENES) == "B D A"
    assert cio.top_genes(v, GENES, k=2) == "B D"


def test_prompt_layout_and_ending():
    ctrl = np.array([1, 5, 0, 3, 2], dtype=np.float32)
    base = np.array([5, 1, 0, 3, 2], dtype=np.float32)
    p = cio.build_prompt(cio.perturbation_text("X", "CC", 0.5), GENES, ctrl, base)
    assert p.startswith(cio.PREAMBLE + "\n\nDrug name: X\nDrug SMILES: CC\nConcentration: 0.5 uM\n\nSource: B D E A\n\n")
    assert p.endswith("Mean Global prediction: A D E B\nTarget: ")
    assert cio.wrap_turn("hi") == "<bos><|turn>user\nhi<turn|>\n<|turn>model\n"


def test_concentration_format():
    assert cio.format_conc(10.0) == "10"
    assert cio.format_conc(0.0316366632677971) == "0.0316367"


def test_baseline_clips_at_zero():
    ctrl = np.array([1.0, 0.5], dtype=np.float32)
    b = cio.make_baseline(ctrl, {"a": 0.5, "B": -2.0}, ["A", "B"])
    assert b.tolist() == [1.5, 0.0]


def test_parse_genes_keeps_known_only_and_order():
    idx = {g: i for i, g in enumerate(GENES)}
    up, down = cio.parse_genes("+c +zzz -a +b -e -qqq junk", idx)
    assert up == ["C", "B"] and down == ["A", "E"]


def test_decoder_inputs_layout():
    idx = {g: i for i, g in enumerate(GENES)}
    base = np.array([10, 20, 30, 40, 50], dtype=np.float32)
    feats, cvals, idxs = cio.decoder_inputs(["C", "B"], ["A"], idx, base)
    assert feats[0] == [1.0, 0.0, 2.0, 1.0] + [0.0] * 7 + [1.0]
    assert feats[1][:4] == [1.0, 1.0, 2.0, 1.0]
    assert feats[2][:4] == [0.0, 0.0, 2.0, 1.0]
    assert cvals == [30.0, 20.0, 10.0] and idxs == [2, 1, 0]
    assert all(len(f) == 12 for f in feats)


def test_assemble_lfc_is_predicted_minus_control():
    ctrl = np.array([1.0, 2.0, 3.0], dtype=np.float32)
    base = np.array([1.5, 2.0, 2.5], dtype=np.float32)
    expr, lfc = cio.assemble(base, ctrl, [0, 2], np.array([0.25, -0.5], dtype=np.float32))
    assert expr.tolist() == [1.75, 2.0, 2.0]
    assert lfc.tolist() == [0.75, 0.0, -1.0]
    expr0, lfc0 = cio.assemble(base, ctrl, [], np.zeros(0))
    assert expr0.tolist() == base.tolist() and lfc0.tolist() == [0.5, 0.0, -0.5]


def test_seed_matches_spec():
    s = cio.seed_for("ABC", "PC-3", 0.1)
    assert s == int.from_bytes(hashlib.sha256(b"ABC|PC-3|0.1").digest()[:8], "big")
    assert s != cio.seed_for("ABC", "VCaP", 0.1)


def test_decoder_loads_strictly_if_available():
    torch = pytest.importorskip("torch")  # only in the inference venv
    from pathlib import Path

    from vcprostate import cellgemma_run as crun

    root = Path(os.environ.get("CELLGEMMA_MODEL_DIR", "cellgemma-e4b"))
    if not (root / "decoders" / "l1000" / "model.safetensors").exists():
        pytest.skip("decoder not present")
    dec, md = crun.load_decoder(root, "l1000")
    assert len(md) == 11923
    out = crun.decode(dec, [[1.0, 0.0, 10.0, 10.0] + [0.0] * 7 + [1.0]], [7.5])
    assert out.shape == (1,) and np.isfinite(out).all() and torch.isfinite(torch.tensor(out)).all()
