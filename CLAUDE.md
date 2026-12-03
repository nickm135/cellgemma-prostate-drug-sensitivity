# CLAUDE.md

Instructions for Claude Code working in this repo.

## What this is

A supervised downstream test of whether CellGemma's predicted gene-expression response improves identification of the more drug-sensitive of two prostate cancer cell lines, PC3 or VCaP, for drugs held out of the downstream training set. GDSC fitted AUC is the external viability endpoint. It is not a zero-shot viability test, and two lines support a claim about PC3 and VCaP only.

**Read PROJECT.md before doing anything.** It holds the design, the frozen inputs, the pre-specified predictor and the limits. Do not deviate from it without saying so explicitly.

## How to work here

Three stages, in order: **pilot verification, full panel, scoring.** Print what each stage specifies at its end. Under the user's overnight instruction (2026-12-02) a stage that verifies cleanly flows into the next without waiting. Hard stops only for: a failed pilot that cannot be explained as an implementation error, a need for spending authorisation, anything that would modify the frozen analysis, or a result believed wrong that cannot be diagnosed. Every machinery fix, decision and ambiguity goes in `docs/NIGHT_LOG.md` with the alternatives considered.

**The objective is soundness, not a positive result.** Keep the pre-specified analysis frozen once results are visible, report null and unfavourable outcomes, document every decision, and choose what could be defended to a reviewer who sees the full commit history.

**After any context compaction, re-read PROJECT.md and CLAUDE.md in full before continuing.** The frozen design lives in these files, not in conversation history.

### Stage 1: pilot verification

One compound at one concentration measured in both PC3 and VCaP in LINCS, chosen on data availability before looking at its GDSC outcome (PROJECT.md Section 4). Use native LINCS vehicle controls from a shared project, the released `l1000` decoder and its mean-shift baseline.

Print: the compound, concentration, control profile IDs, model revision and output file; the verified gene order, expression scale, fold-change direction and finite-output checks; and the comparison of predicted against measured LINCS responses. A weak correlation on one drug is a result. Fix demonstrable implementation errors only.

### Stage 2: full panel

Run the full frozen grid (154 compounds, 2,360 inferences; the 308-inference reduction is not adopted) with a checkpoint after every compound. Do not stop early on how the mean-shift comparison looks. Before provisioning a GPU, time one inference on CPU and report the projected wall-clock. Report as soon as the first two real prediction vectors are saved, then continue.

### Stage 3: scoring

Score the line baseline, chemistry only, and chemistry plus CellGemma on the same held-out drugs, using the frozen folds and scoring logic. Print the paired accuracy differences with their intervals and the detectable-effect bound (PROJECT.md Sections 2.5 to 2.7).

## Hard rules

1. **Never impute, interpolate or synthesise data.** If something is missing, report it missing.
2. **Same numerical precision for every inference** (bf16, one device type per panel run). Mixed precision or mixed CPU and GPU outputs invalidate the comparison. If quantizing, reproduce a published benchmark at that precision first.
3. **Do not download model weights to a machine** unless the user authorises it in chat for a named purpose. Status 2026-12-02: the user asked for a CPU inference timing on a 32 GB machine and for an overnight CPU panel run; the weights were downloaded to this machine (31.9 GB RAM) on that reading, outside the repo at `<local path>`. The user confirmed this was within intent (entry 14). Renting a machine needs spending authorisation: on 2026-12-02 the user authorised one rented 24 GB bf16-capable GPU, expected cost under 20 USD including storage, and no more than that without asking again. Never enter payment details or passwords; the user creates the account and instance.
4. **Metrics are pre-specified in PROJECT.md.** Do not add, drop or substitute metrics after seeing results. If a metric is impossible to compute, say so and stop.
5. **Archive provenance.** Anything proving what was in the training data, and every external file used, goes in `data/provenance/` with the retrieval date and a checksum.
6. **Lock the environment.** Exact pins in `env/`; record every dependency change.
7. **Downloads:** state the filename, source and size first, and do not download anything over 50 MB, or any file the user has not authorised, without asking. Prefer HTTP range reads of only what is needed.
8. **The drug panel, fold assignments and scoring rules are frozen and must never be modified after commit.** They live in `study/frozen/` with checksums in `SHA256SUMS.txt`. Run `python scripts/verify_frozen.py` (also `tests/test_frozen.py`) before any scoring. If a frozen file looks wrong, stop and report it; do not edit it.
9. **Do not tune the pipeline on pilot results** beyond fixing demonstrable implementation errors (a wrong gene order, a sign flip, a scale bug). Do not choose controls, prompts, sampling settings or features because a pilot drug looks better.
10. **Checkpoint every compound during the panel run.** A run must be resumable from the last completed compound, and every saved prediction records the model revision, device, precision, seed and control profile IDs.
11. **Nothing is fitted before the predictor is committed** (PROJECT.md Section 3: model class, feature reduction, how hyperparameters are chosen). Hyperparameters are chosen only inside training folds, never on held-out folds.

## What to flag rather than fix

Stop and raise, do not resolve on your own:

- Any deviation from the pre-specified predictor or the frozen design
- Any result that looks surprisingly good
- Whether a difference is real or a scale, normalisation or gene-mapping artifact
- A conflict between an instruction and a hard rule
- Any claim beyond the data (it belongs in the Discussion, labelled as implication, not finding)

## Style

- Write results to files, not just stdout. Everything must be reproducible from the repo.
- Commit after each stage and after each documented decision, with a message naming it.
- Plain numbers in checkpoint output. No interpretation, that is the reviewer's job.
- No em dashes in prose.
