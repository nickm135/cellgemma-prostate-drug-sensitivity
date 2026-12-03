# GPU runbook for the frozen panel run

Why this exists: the frozen panel needs 2,360 CellGemma inferences (154 compounds, two lines, every shared GDSC library concentration). On this machine's CPU one inference takes about 374 seconds, so the grid would take about 245 hours (`results/panel/timing.json`, `docs/NIGHT_LOG.md` entry 11).

**Authorised 2026-12-02 (user):** one rented 24 GB bf16-capable GPU, expected cost under 20 USD including storage, full 2,360-inference grid (the 308 reduction is not adopted). See `docs/NIGHT_LOG.md` entry 14.

## What only the user can do (about 10 minutes)

Claude has no GPU-provider account, CLI or API key on this machine and does not create accounts, enter a payment method or handle passwords. So:

1. Create an account with a GPU rental provider and add a payment method yourself. Any provider that gives a plain SSH shell on a Linux box works. Examples: Vast.ai, RunPod, Lambda, TensorDock. No recommendation is made on provider; compare the hourly price.
2. Rent one instance:
   - One NVIDIA GPU with 24 GB or more and bf16 support (RTX 4090, RTX 3090, A5000, A10, L4, A6000 are all fine; a 4090 is typically the best speed per dollar). One GPU only, and it must not change for the whole run.
   - 16 GB or more system RAM, **at least 60 GB of disk** (weights 15.5 GB plus the cache), Ubuntu with Python 3.10 or newer, direct internet access (huggingface.co, download.pytorch.org), and a recent NVIDIA driver (the cu132 build of torch 2.15.0 was used; the cu128 index has no 2.15.0).
   - "On-demand" or an interruptible instance both work, because the run checkpoints every compound and resumes. An on-demand instance is safer.
3. Generate an SSH key pair for the run (`ssh-keygen -t ed25519 -f ~/.ssh/cellgemma_gpu`), paste the public key (the `.pub` file) into the provider's SSH key field and start the instance. The private half stays on your machine.
4. Send Claude the SSH host, port and username (for example `root`, `ssh4.vast.ai`, `31234`).
5. Spending guard: put a hard cap on the account (a prepaid balance of 20 USD is the simplest) and **destroy the instance when Claude reports the panel complete**, or tell Claude to and it will print the exact point to do so. Idle boxes keep billing.

## What Claude does after that (all over ssh, no user input)

```bash
# from this machine: ship the committed repo (small) to the box
git archive HEAD | ssh -i ~/.ssh/cellgemma_gpu -p <port> <user>@<host> "mkdir -p ~/vcp && tar -x -C ~/vcp"
# on the box
cd ~/vcp
bash scripts/gpu_box_setup.sh setup    # venv, pinned packages, weights download, SHA-256 check against the manifest, GPU check
bash scripts/gpu_box_setup.sh time     # one compound, timed (14 inferences for most compounds); the run then extrapolates 154 compounds
bash scripts/gpu_box_setup.sh run      # NOTE: the panel actually ran with: python scripts/panel_run.py --device cuda --batch-size 28 --prefill-chunk 1024 (NIGHT_LOG entries 15 and 16)
```

Time and cost are estimates until the timing step: roughly 20 to 40 seconds per inference (4,139-token prompt, about 800 generated tokens), so about 13 to 26 hours for 2,360 inferences. If the measured projection exceeds the budget, Claude reports it before going on; it does not shorten the grid.

`scripts/panel_run.py` writes one checkpoint per compound to `results/panel/compounds/<inchi_key>.npz` (and `.json` with every generated text, seed and token count) and records device, precision, software and model revision in `results/panel/RUN_CONFIG.json`. A rerun skips finished compounds and refuses to continue if the device, precision or software differs from the recorded run. Checkpoints are copied back to this machine periodically and at the end; the box's `results/panel/` is the working copy until then.

Do not run any compound of the panel on a different device type (CLAUDE.md rule 2). Any partial CPU panel output, if it exists, must be discarded before the GPU run (none exists).

## After the run (on this machine, analysis environment `vcprostate`)

```powershell
python scripts/assemble_decoded_lfc.py     # results/panel/decoded_lfc.csv from the checkpoints
python scripts/verify_frozen.py
python scripts/score.py                    # results/scoring/scores.json and per-drug files
```

`score.py` verifies the frozen inputs, keeps only compounds with a complete grid (nothing imputed, exclusions listed), and reports the three arms with paired differences and intervals as pre-specified in PROJECT.md Sections 2.5 to 2.7 and 3, plus the mean-shift correlation diagnostic.

## The 308-inference reduction is not part of this runbook

One inference per line and compound would change the frozen feature definition (PROJECT.md Section 5). The user decided on 2026-12-02 not to adopt it.
