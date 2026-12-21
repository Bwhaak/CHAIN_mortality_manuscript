"""Figure 2 from private cross-validation, projection and Cox outputs."""
from pathlib import Path
import sys
import os, re, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.font_manager as fm
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib import font_manager
family = "FreeSans" if any(f.name == "FreeSans" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": [family],
                     "mathtext.fontset":"custom", "mathtext.rm":family, "mathtext.it":family + ":italic",
                     "mathtext.bf":family + ":bold", "mathtext.cal":family, "font.size":9, "axes.linewidth":.8})

if len(sys.argv) != 2:
    raise SystemExit("Usage: python figure_2/plot.py PRIVATE_FIGURE_2_OUTPUT_DIRECTORY")
RUN = COX = OUT = Path(sys.argv[1])
MORT, SURV, GRID = "#b03a2e", "#1f6f8b", "#9aa3ad"
MODELS = [("Clinical", "Clinical", "#0072B2"), ("Microbiome", "Microbiome only", "#E69F00"), ("Combined", "Microbiome + clinical", "#009E73")]
met = pd.read_csv(f"{RUN}/prediction_metrics.csv")
met = met[(met.Validation == "internal") & (met.Tier == "core") & (met.Algorithm == "Elastic net")]

def wroc(y, s, w):
    o = np.argsort(-s, kind="mergesort"); y, s, w = y[o], s[o], w[o]
    tp = np.cumsum(w * y); fp = np.cumsum(w * (1 - y)); keep = np.r_[np.diff(s) != 0, True]
    tpr = np.r_[0, tp[keep] / tp[-1]]; fpr = np.r_[0, fp[keep] / fp[-1]]
    return fpr, tpr, sum(np.diff(fpr) * (tpr[1:] + tpr[:-1]) / 2)

fig = plt.figure(figsize=(13.0, 12.6))
gsT = fig.add_gridspec(1, 3, left=.06, right=.985, top=.955, bottom=.655, wspace=.24)
gsB = fig.add_gridspec(1, 3, left=.155, right=.985, top=.585, bottom=.045, wspace=.95)
def letter(ax, L, dx=-.13): ax.text(dx, 1.06, L, transform=ax.transAxes, fontsize=15, fontweight="bold")

for j, (h, L) in enumerate(((30, "A"), (180, "B"))):
    ax = fig.add_subplot(gsT[0, j]); pr = pd.read_csv(f"{RUN}/{h}d_benchmark_internal_predictions.csv")
    m = met[met.Horizon == h]; m = m[m.n == m.n.max()].set_index("Stem")
    assert m.index.is_unique
    for stem, lab, col in MODELS:
        x = pr[["y", "w", f"{stem}_ENet"]].dropna(); fpr, tpr, auc = wroc(x.y.values.astype(float), x[f"{stem}_ENet"].values, x.w.values)
        r = m.loc[stem]; assert abs(auc - r.AUC) < 2e-3, (h, stem, auc, r.AUC); assert len(x) == r.n, (h, stem, len(x), r.n)
        ax.step(fpr, tpr, where="post", color=col, lw=1.8, label=f"{lab}  {r.AUC:.3f} ({r.AUC_LCL:.3f}–{r.AUC_UCL:.3f})")
    ax.plot([0, 1], [0, 1], color=GRID, lw=.9, ls="--", zorder=0)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.005); ax.set_aspect("equal")
    for sd in ("top", "right"): ax.spines[sd].set_visible(False)
    ax.set_xlabel("False positive rate (1 − specificity)", fontsize=8.6); ax.set_ylabel("True positive rate (sensitivity)", fontsize=8.6)
    ax.set_title(f"{h}-day mortality\nelastic net, repeated internal cross-validation", fontsize=9.6, pad=5)
    ax.legend(loc="lower right", frameon=False, fontsize=7.2, handlelength=1.5, title="weighted AUC (95% CI)", title_fontsize=7.2, alignment="left")
    letter(ax, L, -.2)

ax = fig.add_subplot(gsT[0, 2]); tx = pd.read_csv(OUT / "risk.tsv", sep="\t")
thr = float(open(OUT / "youden.txt").read()); lo, hi = np.quantile(tx.risk, [.02, .98])
cmap = LinearSegmentedColormap.from_list("bwr_muted", ["#3b5aa6", "#ffffff", "#9b2226"])
tx = tx.sort_values("risk")
sc = ax.scatter(tx.taxumap1, tx.taxumap2, c=tx.risk.clip(lo, hi), cmap=cmap, norm=TwoSlopeNorm(vmin=lo, vcenter=thr, vmax=hi), s=7, lw=0)
for sd in ("top", "right"): ax.spines[sd].set_visible(False)
ax.set_xlabel("TaxUMAP 1", fontsize=8.6); ax.set_ylabel("TaxUMAP 2", fontsize=8.6)
ax.set_title("Microbiome-only 180-day risk\nelastic net, out-of-fold", fontsize=9.6, pad=5)
cax = ax.inset_axes([.05, .07, .26, .035]); cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
cb.set_ticks([lo, thr, hi]); cb.set_ticklabels([f"{lo:.2f}", f"{thr:.2f}", f"{hi:.2f}"]); cb.ax.tick_params(labelsize=6.6, length=2)
cb.set_label("predicted risk", fontsize=7.2, labelpad=3); cb.ax.xaxis.set_label_position("top"); cb.outline.set_linewidth(.5)
letter(ax, "C", -.16)

def lab(p):
    s = re.sub(r"^s__", "", p); g, sp = s.split("_", 1) if "_" in s else (s, "")
    g = re.sub(r"_[A-Z]$", "", g); sp = re.sub(r"^[A-Z]_", "", sp)          # Campylobacter_D jejuni -> Campylobacter jejuni
    return "$\\it{" + (g + " " + sp).replace(" ", "\\ ").replace("_", "\\_") + "}$"
for j, (f, title, L) in enumerate((("uncorrected", "Unadjusted", "D"), ("minimal", "Baseline adjustment", "E"), ("extended", "Extended adjustment", "F"))):
    d = pd.read_csv(f"{COX}/cox_{f}_180d.csv"); assert d.n.iloc[0] == 1573 and d.events.iloc[0] == 262
    d = d[(d.P_adjusted < .05) & ((d.lower95 > 1) | (d.upper95 < 1))].sort_values("HR").reset_index(drop=True)
    ax = fig.add_subplot(gsB[0, j])
    for i, r in d.iterrows():
        c = MORT if r.HR > 1 else SURV
        ax.plot([r.lower95, r.upper95], [i, i], color=c, lw=1.6, solid_capstyle="round", zorder=2)
        ax.plot(r.HR, i, "o", ms=5.2, mfc=c, mec=c, zorder=3)
    ax.set_xscale("log"); ax.set_xlim(.70, 1.35); ax.set_xticks([.75, 1, 1.25]); ax.set_xticklabels(["0.75", "1", "1.25"]); ax.minorticks_off()
    ax.set_yticks(range(len(d))); ax.set_yticklabels([lab(p) for p in d.predictor], fontsize=7.4); ax.set_ylim(-.8, len(d) - .2)
    ax.axvline(1, color=GRID, lw=.9, ls="--", zorder=0)
    for sd in ("top", "right"): ax.spines[sd].set_visible(False)
    ax.set_title(f"{title}\n{len(d)} taxa at FDR < 0.05", fontsize=9.6, pad=5)
    ax.set_xlabel("HR per unit CLR abundance, 180 days", fontsize=8.2)
    letter(ax, L, -1.02 if j == 0 else -.98)
fig.legend([Line2D([], [], color=MORT, lw=1.8, marker="o", ms=5.2), Line2D([], [], color=SURV, lw=1.8, marker="o", ms=5.2)],
           ["mortality-associated (HR > 1)", "survival-associated (HR < 1)"], loc="lower center", bbox_to_anchor=(.57, -.012), ncol=2, frameon=False, fontsize=8.6)

fig.savefig(OUT / "Figure2.pdf", bbox_inches="tight")
plt.close(fig)
