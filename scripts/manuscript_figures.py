"""Manuscript figures 1 to 4, S1 to S3. Matplotlib; vector PDF and 300 dpi PNG; one style; Okabe-Ito palette.
Reads results/manuscript/*.csv (made by scripts/manuscript_figdata.py) and results/scoring/scores.json. Writes
docs/manuscript/figures/. Usage (repo root, vcprostate env): python scripts/manuscript_figures.py
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results" / "manuscript"
FIG = ROOT / "docs" / "manuscript" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.labelsize": 7,
                     "axes.titlesize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42,
                     "ps.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300, "figure.dpi": 150})
# Okabe-Ito
C = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442", "blue": "#0072B2",
     "vermillion": "#D55E00", "purple": "#CC79A7", "grey": "#7F7F7F", "lightgrey": "#D9D9D9"}
ARM = {"line_baseline": ("Line baseline", C["grey"]), "chemistry": ("Chemistry only", C["blue"]),
       "chemistry_plus_cellgemma": ("Chemistry + CellGemma", C["orange"]),
       "negative_control_a_mean_shift_only": ("Control a: mean-shift-only feature", C["sky"]),
       "negative_control_b_permuted_rows": ("Control b: CellGemma rows permuted", C["purple"]),
       "planted_signal": ("Pipeline check: planted signal", C["green"])}
MM = 1 / 25.4


def save(fig, name: str) -> None:
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def panel_label(ax, s: str, x: float = -0.12, y: float = 1.06) -> None:
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


def box(ax, xy, w, h, text, fc="#FFFFFF", ec=C["black"], fs=6.5, bold=False, lw=0.7):
    ax.add_patch(FancyBboxPatch(xy, w, h, boxstyle="round,pad=0.0,rounding_size=0.012", fc=fc, ec=ec, lw=lw))
    ax.text(xy[0] + w / 2, xy[1] + h / 2, text, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal", linespacing=1.25)


def arrow(ax, p, q):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=7, lw=0.8, color=C["black"], shrinkA=0, shrinkB=0))


def fig1() -> None:
    fig = plt.figure(figsize=(180 * MM, 98 * MM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.text(0.01, 0.975, "a", fontsize=9, fontweight="bold", va="top")
    ax.text(0.01, 0.40, "b", fontsize=9, fontweight="bold", va="top")
    y0, h = 0.64, 0.27
    xs = [0.02, 0.215, 0.41, 0.605, 0.80]
    w = 0.165
    box(ax, (xs[0], y0), w, h, "Drug panel\n154 GDSC2 compounds,\nSMILES, 7 to 21 shared\nlibrary doses", fc="#F2F2F2")
    box(ax, (xs[1], y0), w, h, "Prompt per compound,\nline and dose:\ndrug, dose and the\nline's DMSO control", fc="#F2F2F2")
    box(ax, (xs[2], y0), w, h, "CellGemma E4B (bf16):\nranked +/- gene list,\nl1000 decoder to\nlog-fold change", fc="#FDF1D6", ec=C["orange"])
    box(ax, (xs[3], y0), w, h, "Difference feature:\nPC-3 minus VCaP,\ntrapezoid over log\ndose, one per drug", fc="#FDF1D6", ec=C["orange"])
    box(ax, (xs[4], y0), 0.18, h, "Ridge classifier:\nMorgan fingerprint\nplus feature, sign of\nAUC difference", fc="#DCEBF6", ec=C["blue"])
    for a_, b_ in zip(xs[:-1], xs[1:]):
        arrow(ax, (a_ + w + 0.004, y0 + h / 2), (b_ - 0.004, y0 + h / 2))
    ax.text(xs[1] + w / 2, y0 - 0.025, "run for PC-3 and VCaP", ha="center", va="top", fontsize=6, color=C["grey"], style="italic")
    ax.text(xs[2] + w / 2, y0 - 0.025, "11,923 genes; 5 samples\nper line in Fig. 4", ha="center", va="top", fontsize=6, color=C["grey"], style="italic", linespacing=1.2)
    box(ax, (0.80, 0.47), 0.18, 0.085, "GDSC2 fitted AUC:\nsign of AUC(PC-3) -\nAUC(VCaP)", fc="#F2F2F2", fs=6)
    arrow(ax, (0.89, 0.47 + 0.085 + 0.003), (0.89, y0 - 0.004))
    ax.text(0.02, 0.54, "Arms scored on the same held-out drugs: line baseline | chemistry only | chemistry + CellGemma", fontsize=6.5, va="center")
    ax.text(0.02, 0.49, "Controls: constant mean-shift feature | CellGemma rows permuted | planted signal (pipeline check)", fontsize=6.5, va="center", color=C["grey"])
    gx, gy, cw, ch = 0.12, 0.04, 0.095, 0.043
    sizes = [31, 31, 31, 31, 30]
    for r in range(5):
        for c in range(5):
            ax.add_patch(Rectangle((gx + c * cw, gy + (4 - r) * ch), cw - 0.004, ch - 0.006, fc=C["orange"] if r == c else C["lightgrey"], ec="none"))
        ax.text(gx - 0.008, gy + (4 - r) * ch + ch / 2 - 0.003, f"split {r + 1}", ha="right", va="center", fontsize=6)
    for c in range(5):
        ax.text(gx + c * cw + cw / 2 - 0.002, gy + 5 * ch + 0.008, f"fold {c + 1} (n={sizes[c]})", ha="center", va="bottom", fontsize=5.8)
    ax.add_patch(Rectangle((0.66, 0.27), 0.022, 0.024, fc=C["lightgrey"], ec="none")); ax.text(0.69, 0.282, "train", fontsize=6.5, va="center")
    ax.add_patch(Rectangle((0.66, 0.225), 0.022, 0.024, fc=C["orange"], ec="none")); ax.text(0.69, 0.237, "held out (predicted)", fontsize=6.5, va="center")
    ax.text(0.66, 0.15, "Scaffold-held-out: no Murcko scaffold spans\ntwo folds. Each drug is predicted once, from a\nmodel fitted on the other four folds. No\nhyperparameter is tuned (ridge alpha = 1).", fontsize=6, va="center", color=C["grey"], linespacing=1.3)
    save(fig, "fig1_study_design")


def fig2() -> None:
    d = pd.read_csv(DATA / "fig2_accuracy.csv").set_index("arm")
    s = json.loads((ROOT / "results" / "scoring" / "scores.json").read_text(encoding="utf-8"))
    order = ["line_baseline", "chemistry", "chemistry_plus_cellgemma", "negative_control_a_mean_shift_only", "negative_control_b_permuted_rows", "planted_signal"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(180 * MM, 62 * MM), gridspec_kw={"width_ratios": [1.55, 1]})
    for i, k in enumerate(order):
        r = d.loc[k]
        a.errorbar(r.accuracy * 100, i, xerr=[[(r.accuracy - r.ci_lo) * 100], [(r.ci_hi - r.accuracy) * 100]], fmt="o", color=ARM[k][1], ms=4.5, lw=1.1, capsize=2, capthick=0.9)
        a.text(101.5, i, f"{int(r.correct)}/154", va="center", fontsize=6.5)
    a.axvline(50, color=C["black"], lw=0.7, ls=(0, (4, 3))); a.text(50.4, -0.62, "chance", fontsize=6, va="bottom")
    a.axvline(d.loc["line_baseline"].accuracy * 100, color=C["grey"], lw=0.7, ls=":"); a.text(d.loc["line_baseline"].accuracy * 100 + 0.4, -0.62, "line baseline", fontsize=6, color=C["grey"], va="bottom")
    a.set_yticks(range(len(order))); a.set_yticklabels([ARM[k][0] for k in order]); a.invert_yaxis()
    a.set_xlim(45, 106); a.set_xlabel("Accuracy on 154 held-out drugs (%), 95% interval over drugs"); a.set_ylim(5.7, -0.9)
    panel_label(a, "a", x=-0.62)
    pdiff = s["ridge"]["paired_differences"]
    lab = [("chemistry_plus_cellgemma minus chemistry", "CellGemma added\n(vs chemistry only)", C["orange"]), ("chemistry_plus_cellgemma minus line_baseline", "Chemistry + CellGemma\nvs line baseline", C["orange"]),
           ("chemistry minus line_baseline", "Chemistry only\nvs line baseline", C["blue"])]
    for i, (k, t, col) in enumerate(lab):
        v = pdiff[k]
        b.errorbar(v["mean_diff"] * 100, i, xerr=[[(v["mean_diff"] - v["drug_resampled_95"][0]) * 100], [(v["drug_resampled_95"][1] - v["mean_diff"]) * 100]], fmt="s", color=col, ms=4.2, lw=1.1, capsize=2, capthick=0.9)
        b.text(14.5, i, f"{round(v['mean_diff'] * 154):+d}", va="center", fontsize=6.5)
    b.axvline(0, color=C["black"], lw=0.7)
    b.set_yticks(range(3)); b.set_yticklabels([t for _, t, _ in lab]); b.invert_yaxis(); b.set_xlim(-14, 17); b.set_ylim(2.6, -0.6)
    b.set_xlabel("Paired difference in accuracy (points)"); panel_label(b, "b", x=-0.7)
    b.text(14.5, -0.45, "drugs", fontsize=6, ha="left", va="center")
    fig.subplots_adjust(wspace=0.95, left=0.2, right=0.97, bottom=0.2, top=0.93)
    save(fig, "fig2_main_result")


def fig3() -> None:
    d = pd.read_csv(DATA / "fig3_correlations.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(180 * MM, 70 * MM), gridspec_kw={"width_ratios": [1.1, 1]})
    rng = np.random.default_rng(3)
    cols = [("pearson_PC3_vs_shift", "PC-3\nvs its mean shift", C["blue"]), ("pearson_VCaP_vs_shift", "VCaP\nvs its mean shift", C["vermillion"]),
            ("pearson_diff_vs_Mshift", "PC-3 minus VCaP\nvs mean-shift difference", C["orange"])]
    for i, (c, t, col) in enumerate(cols):
        v = d[c].to_numpy()
        a.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=5, color=col, alpha=0.55, lw=0, zorder=2)
        a.hlines(np.median(v), i - 0.3, i + 0.3, color=C["black"], lw=1.3, zorder=3)
        a.text(i + 0.33, np.median(v), f"{np.median(v):.2f}", va="center", fontsize=6.5)
    for j in range(len(d)):  # thin paired lines PC-3 -> VCaP
        a.plot([0, 1], [d.pearson_PC3_vs_shift[j], d.pearson_VCaP_vs_shift[j]], color=C["lightgrey"], lw=0.25, zorder=1)
    a.axhline(0, color=C["black"], lw=0.5)
    a.set_xticks(range(3)); a.set_xticklabels([t for _, t, _ in cols]); a.set_xlim(-0.5, 2.8); a.set_ylim(-0.25, 1.02)
    a.set_ylabel("Pearson correlation across 11,923 genes"); panel_label(a, "a", x=-0.2)
    x = (d.pearson_PC3_vs_shift + d.pearson_VCaP_vs_shift) / 2
    b.scatter(x, d.pearson_diff_vs_Mshift, s=7, color=C["orange"], alpha=0.7, lw=0)
    b.axhline(0, color=C["black"], lw=0.5); b.plot([0, 1], [0, 1], color=C["grey"], lw=0.7, ls=":")
    b.text(0.86, 0.80, "y = x", fontsize=6, color=C["grey"], rotation=52)
    b.set_xlim(0.5, 1.0); b.set_ylim(-0.25, 1.0)
    b.set_xlabel("Mean of the two per-line correlations"); b.set_ylabel("Correlation of the PC-3 minus VCaP feature")
    panel_label(b, "b", x=-0.2)
    b.text(0.04, 0.96, f"154 compounds; median feature\ncorrelation {np.median(d.pearson_diff_vs_Mshift):.2f} (Pearson),\n{np.median(d.spearman_diff_vs_Mshift):.2f} (Spearman)", ha="left", va="top", fontsize=6.3, transform=b.transAxes)
    fig.subplots_adjust(wspace=0.32, left=0.08, right=0.98, bottom=0.2, top=0.93)
    save(fig, "fig3_mechanism")


def fig4() -> None:
    d = pd.read_csv(ROOT / "results" / "variance_check" / "per_compound.csv")
    fig, ax = plt.subplots(2, 2, figsize=(180 * MM, 120 * MM))
    a, b, c, e = ax[0, 0], ax[0, 1], ax[1, 0], ax[1, 1]
    y = np.arange(len(d))
    for i in y:
        a.plot([d.within_sd_rms_PC3[i], d.within_sd_rms_VCaP[i]], [i, i], color=C["lightgrey"], lw=0.8, zorder=1)
    a.scatter(d.within_sd_rms_PC3, y, s=14, color=C["blue"], lw=0, zorder=2, label="PC-3")
    a.scatter(d.within_sd_rms_VCaP, y, s=14, color=C["vermillion"], lw=0, zorder=2, label="VCaP")
    a.set_yticks(y); a.set_yticklabels(d.drug_name); a.invert_yaxis(); a.set_xlim(0, 0.42)
    a.set_xlabel("Per-gene SD across 5 samples (root mean square)"); a.legend(frameon=False, loc="center right"); panel_label(a, "a", x=-0.42)
    ns = [1, 3, 5]
    for i in y:
        b.plot(ns, [d[f"n{n}_D_energy_observed_mean"][i] for n in ns], color=C["orange"], lw=0.7, alpha=0.55, marker="o", ms=2.2)
        b.plot(ns, [d[f"n{n}_noise_energy_expected"][i] for n in ns], color=C["grey"], lw=0.7, alpha=0.55, marker="o", ms=2.2)
    b.plot(ns, [d[f"n{n}_D_energy_observed_mean"].median() for n in ns], color=C["orange"], lw=2, label="observed squared norm of D")
    b.plot(ns, [d[f"n{n}_noise_energy_expected"].median() for n in ns], color=C["grey"], lw=2, label="expected from sampling noise")
    b.set_yscale("log"); b.set_xticks(ns); b.set_xlabel("Samples averaged per line (n)"); b.set_ylabel("Squared norm over 11,923 genes")
    b.set_ylim(40, 4e4); b.legend(frameon=False, loc="upper right", fontsize=6); panel_label(b, "b", x=-0.2)
    for i in y:
        c.plot(ns, [d[f"n{n}_pearson_D_vs_M"][i] for n in ns], color=C["blue"], lw=0.7, alpha=0.5, marker="o", ms=2.2)
    c.plot(ns, [d[f"n{n}_pearson_D_vs_M"].median() for n in ns], color=C["blue"], lw=2, label="observed")
    c.plot(ns, [d[f"n{n}_pearson_D_vs_M_if_E_is_pure_noise"].median() for n in ns], color=C["black"], lw=1.4, ls=(0, (4, 3)), label="expected if the line-specific part were pure noise")
    c.axhline(0, color=C["black"], lw=0.5); c.set_xticks(ns); c.set_xlabel("Samples averaged per line (n)")
    c.set_ylabel("Pearson of D with mean-shift difference"); c.set_ylim(-0.04, 0.2); c.legend(frameon=False, loc="upper left", fontsize=6); panel_label(c, "c", x=-0.2)
    for i in y:
        e.plot(ns, [d[f"reliability_E_n{n}"][i] for n in ns], color=C["green"], lw=0.7, alpha=0.5, marker="o", ms=2.2)
    e.plot(ns, [d[f"reliability_E_n{n}"].median() for n in ns], color=C["green"], lw=2)
    zi = d.index[d.drug_name == "ZM447439"][0]
    e.text(5.08, d["reliability_E_n5"][zi], "ZM447439", fontsize=6, va="center")
    e.set_xlim(0.8, 6.0); e.set_ylim(0, 1.02); e.set_xticks(ns); e.set_xlabel("Samples averaged per line (n)"); e.set_ylabel("Reliability of the line-specific component")
    panel_label(e, "d", x=-0.2)
    fig.subplots_adjust(wspace=0.55, hspace=0.5, left=0.17, right=0.98, bottom=0.11, top=0.95)
    save(fig, "fig4_sampling_variance")


def figS1() -> None:
    d = pd.read_csv(DATA / "s1_per_drug_credits.csv")  # the released file has abs_auc_difference_rank instead of the GDSC values
    d = (d.sort_values("auc_difference", key=lambda s: s.abs(), ascending=False) if "auc_difference" in d else d.sort_values("abs_auc_difference_rank")).reset_index(drop=True)
    arms = ["line_baseline", "chemistry", "chemistry_plus_cellgemma", "negative_control_a_mean_shift_only", "negative_control_b_permuted_rows"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(180 * MM, 88 * MM), gridspec_kw={"width_ratios": [1.5, 1]})
    mat = d[arms].to_numpy().T
    cmap = mpl.colors.ListedColormap([C["lightgrey"], C["blue"]])
    a.imshow(mat, aspect="auto", cmap=cmap, interpolation="nearest", vmin=0, vmax=1)
    a.set_yticks(range(len(arms))); a.set_yticklabels([ARM[k][0].replace("Control a: ", "a: ").replace("Control b: ", "b: ") for k in arms])
    a.set_xlabel("154 drugs, ordered by |AUC(PC-3) - AUC(VCaP)| (largest left)"); a.spines[:].set_visible(False)
    a.set_xticks([0, 50, 100, 153]); a.set_xticklabels(["1", "51", "101", "154"]); panel_label(a, "a", x=-0.3)
    a.text(0.0, -0.18, "blue = correct, grey = wrong", fontsize=6, transform=a.transAxes, color=C["grey"])
    n = len(arms)
    agree = np.array([[float((d[x] == d[y]).mean()) for y in arms] for x in arms])
    im = b.imshow(agree, cmap="Blues", vmin=0.5, vmax=1.0)
    for i in range(n):
        for j in range(n):
            b.text(j, i, f"{agree[i, j] * 100:.0f}", ha="center", va="center", fontsize=6, color="white" if agree[i, j] > 0.8 else "black")
    short = ["Line", "Chem", "Chem+CG", "Ctrl a", "Ctrl b"]
    b.set_xticks(range(n)); b.set_xticklabels(short, rotation=45, ha="right"); b.set_yticks(range(n)); b.set_yticklabels(short)
    b.spines[:].set_visible(False); panel_label(b, "b", x=-0.35)
    b.set_title("Drugs with the same call (%)", fontsize=6.5)
    fig.subplots_adjust(wspace=0.55, left=0.17, right=0.98, bottom=0.2, top=0.9)
    save(fig, "figS1_per_drug_agreement")


def figS2() -> None:
    d = pd.read_csv(DATA / "s2_predicted_vs_measured.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(180 * MM, 68 * MM), gridspec_kw={"width_ratios": [1, 1]})
    lim = (-0.3, 0.3)
    a.scatter(d.pearson_Mshift_vs_measured, d.pearson_cellgemma_diff_vs_measured, s=9, color=C["orange"], lw=0, alpha=0.85)
    a.plot(lim, lim, color=C["grey"], lw=0.7, ls=":"); a.axhline(0, color=C["black"], lw=0.4); a.axvline(0, color=C["black"], lw=0.4)
    a.set_xlim(*lim); a.set_ylim(*lim)
    a.set_xlabel("Mean-shift difference vs measured feature (Pearson)"); a.set_ylabel("CellGemma feature vs measured feature (Pearson)")
    a.set_title(f"PC-3 minus VCaP feature, {len(d)} compounds", fontsize=6.8); panel_label(a, "a", x=-0.22)
    m = d.dropna(subset=["matched_dose_pearson_cellgemma_PC3"])
    for lab, col in (("PC3", C["blue"]), ("VCaP", C["vermillion"])):
        b.scatter(m[f"matched_dose_pearson_mean_shift_{lab}"], m[f"matched_dose_pearson_cellgemma_{lab}"], s=11, color=col, lw=0, alpha=0.85, label="PC-3" if lab == "PC3" else "VCaP")
    b.plot([-0.3, 0.8], [-0.3, 0.8], color=C["grey"], lw=0.7, ls=":"); b.axhline(0, color=C["black"], lw=0.4); b.axvline(0, color=C["black"], lw=0.4)
    b.set_xlim(-0.3, 0.8); b.set_ylim(-0.3, 0.8); b.legend(frameon=False, loc="upper left")
    b.set_xlabel("Mean-shift vector vs measured change (Pearson)"); b.set_ylabel("CellGemma vs measured change (Pearson)")
    b.set_title(f"Per line, at a measured dose on the frozen grid, {len(m)} compounds", fontsize=6.8); panel_label(b, "b", x=-0.22)
    fig.subplots_adjust(wspace=0.35, left=0.09, right=0.98, bottom=0.17, top=0.9)
    save(fig, "figS2_predicted_vs_measured")


def figS3() -> None:
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    r = json.loads((ROOT / "results" / "variance_check" / "cross_compound.json").read_text(encoding="utf-8"))
    names = r["compounds"]
    K = len(names)
    idx = {n: i for i, n in enumerate(names)}
    order = [int(i) for i in np.argsort(-np.array(r["_S"]))]  # by stable energy, largest first
    mat_b = np.full((K, K), np.nan)
    mat_c = np.full((K, K), np.nan)
    for (a, b), vb, vc in zip(r["pairs"], r["_b"], r["_c"]):
        i, j = idx[a], idx[b]
        mat_b[i, j] = mat_b[j, i] = vb
        mat_c[i, j] = mat_c[j, i] = vc
    np.fill_diagonal(mat_b, r["_w"])
    cmap = LinearSegmentedColormap.from_list("bw_v", [C["blue"], "#FFFFFF", C["vermillion"]])
    norm = TwoSlopeNorm(vmin=-0.3, vcenter=0.0, vmax=1.0)
    fig, axes = plt.subplots(1, 2, figsize=(180 * MM, 92 * MM))
    lab = [names[i] for i in order]
    for ax, mat, title, tag in ((axes[0], mat_b, "Single samples (diagonal: replicate pairs)", "a"),
                                (axes[1], mat_c, "Five-sample means", "b")):
        m = mat[np.ix_(order, order)]
        im = ax.imshow(np.ma.masked_invalid(m), cmap=cmap, norm=norm)
        for i in range(K):
            for j in range(K):
                if not np.isnan(m[i, j]):
                    ax.text(j, i, f"{m[i, j]:.2f}", ha="center", va="center", fontsize=4.6, color="black" if abs(m[i, j]) < 0.65 else "white")
        ax.set_xticks(range(K)); ax.set_xticklabels(lab, rotation=60, ha="right"); ax.set_yticks(range(K)); ax.set_yticklabels(lab if tag == "a" else [])
        ax.set_title(title, fontsize=6.6); panel_label(ax, tag, x=-0.45 if tag == "a" else -0.04, y=1.08)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.tick_params(length=0)
    fig.subplots_adjust(left=0.14, right=0.88, wspace=0.06, bottom=0.27, top=0.9)
    cax = fig.add_axes([0.9, 0.27, 0.015, 0.63])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Pearson correlation across genes"); cb.outline.set_visible(False)
    save(fig, "figS3_cross_compound_similarity")


if __name__ == "__main__":
    fig1(); fig2(); fig3(); fig4(); figS1(); figS2(); figS3()
    print(sorted(p.name for p in FIG.iterdir()))
