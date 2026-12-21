"""Figure 3. Read the submitted panel H directly from the final logistic fits.

Run from the private results directory after the R exports. Use --check-h to
validate the seven panel H series without reading any Kaplan-Meier files.
"""
import argparse
from pathlib import Path
import math

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D


def final_panel(directory, species):
    """Select only the submitted fits and verify their pooled prediction grid."""
    models = pd.read_csv(directory / "3H_models.csv", float_precision="round_trip")
    c = pd.read_csv(directory / "3H_curves.csv", float_precision="round_trip")
    m = models.loc[models.analysis == "v19"].set_index("species")
    if len(m) != 7 or set(m.index) != set(species) or m.index.has_duplicates:
        raise ValueError("Expected exactly one v19 fit for each of the seven species.")
    if not ((m.n == 1534) & (m.deaths == 262)).all():
        raise ValueError("Panel H requires 1,534 children and 262 deaths in each fit.")
    if set(c.columns) != {"log10_abundance", *species} or len(c) != 501:
        raise ValueError("Expected the final 501-point grid for all seven species.")
    x = c.log10_abundance.to_numpy()
    if not (-0.006 < x[-1] < -0.005 and np.allclose(
            x, np.linspace(-6, x[-1], 501), rtol=0, atol=1e-10)):
        raise ValueError("Unexpected pooled abundance range or grid spacing.")
    frames = []
    for name in species:
        row = m.loc[name]
        y = c[name].to_numpy()
        if not ((y > 0) & (y < 0.25)).all():
            raise ValueError(f"{name} has missing or out-of-range probabilities.")
        if not np.allclose(y[[0, -1]], [row.risk_at_min, row.risk_at_max],
                           rtol=0, atol=1e-9):
            raise ValueError(f"{name} endpoints do not match the fitted model.")
        logit = np.log(y / (1 - y))
        if not np.allclose(logit, logit[0] + row.beta * (x - x[0]),
                           rtol=0, atol=1e-8):
            raise ValueError(f"{name} curve does not match the fitted model.")
        if not (row.se > 0 and 0 <= row.p <= 1 and math.isclose(
                row.p, math.erfc(abs(row.beta / row.se) / math.sqrt(2)),
                rel_tol=1e-7, abs_tol=1e-12)):
            raise ValueError(f"{name} Wald test is inconsistent with its coefficient.")
        frames.append(pd.DataFrame(dict(species=name, x=x, prob=y, p=row.p, n=row.n)))
    return pd.concat(frames, ignore_index=True)


ital = lambda s: "$\\it{" + s.replace(" ", "\\ ") + "}$"
SPC = {"Ligilactobacillus salivarius": "#39568C", "Limosilactobacillus fermentum": "#6E9DB5", "Ligilactobacillus ruminis": "#C96A3D",
       "Campylobacter jejuni": "#D64C4C", "Klebsiella pneumoniae": "#84BD5A", "Faecalibacterium longum": "#8C6BB1", "Prevotella copri": "#E3AB34"}
NONC = "#9aa3ad"; TT = [0, 30, 60, 90, 120, 150, 180]
PANELS = [("A", "Ligilactobacillus salivarius", 0, 0), ("B", "Limosilactobacillus fermentum", 0, 1), ("C", "Ligilactobacillus ruminis", 0, 2),
          ("D", "Campylobacter jejuni", 1, 0), ("E", "Klebsiella pneumoniae", 1, 1), ("F", "Faecalibacterium longum", 2, 0), ("G", "Prevotella copri", 2, 1)]
fmtp = lambda p: "p<0.001" if p < .001 else f"p={p:.3f}"


def draw_figure(directory, H):
    family = "FreeSans" if any(f.name == "FreeSans" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": [family],
                         "mathtext.fontset": "custom", "mathtext.cal": "DejaVu Sans", "mathtext.rm": family,
                         "mathtext.it": family + ":italic", "mathtext.bf": family + ":bold",
                         "font.size": 9, "axes.linewidth": .8, "path.simplify": False})
    D = str(directory)
    km = pd.read_csv(f"{D}/fig3_km_curves.tsv", sep="\t"); rk = pd.read_csv(f"{D}/fig3_numbers_at_risk.tsv", sep="\t")
    lr = pd.read_csv(f"{D}/fig3_logrank.tsv", sep="\t").set_index("species")
    fig = plt.figure(figsize=(13.0, 13.6))
    gs = fig.add_gridspec(8, 3, left=.075, right=.985, top=.925, bottom=.055, wspace=.16, hspace=.10,
                          height_ratios=[3.2, .78, .62, 3.2, .78, .62, 3.2, .78])
    ROW = [0, 3, 6]
    ylo = np.floor((km[km.time <= 180].surv.min() - .04) * 10) / 10
    for letter, sp, r, c in PANELS:
        ax = fig.add_subplot(gs[ROW[r], c]); col = SPC[sp]; s = km[km.species == sp]; r180 = rk[(rk.species == sp) & (rk.time == 180)].set_index("group")
        ends = []
        for g, cc in (("non-carrier", NONC), ("carrier", col)):
            x = s[(s.group == g) & (s.time <= 180)].sort_values("time"); t = np.r_[0, x.time.values]; v = np.r_[1, x.surv.values]
            if r180.loc[g, "n_risk"] > 0 and t[-1] < 180: t = np.r_[t, 180]; v = np.r_[v, v[-1]]   # carry to day 180 while followed
            ax.step(t, v, where="post", color=cc, lw=1.8)
            ends.append([float(r180.loc[g, "surv"]), float(r180.loc[g, "surv"]), cc])
        ends.sort(key=lambda e: -e[0])
        if ends[0][1] - ends[1][1] < .036: ends[1][1] = ends[0][1] - .036
        for tv, yl, cc in ends: ax.text(183, yl, f"{100 * tv:.0f}%", color=cc, fontsize=7.6, va="center", ha="left")
        ax.axvline(30, color=NONC, lw=.9, ls="--", zorder=0)
        p = lr.loc[sp]
        ax.text(.03, .04, f"log-rank\n  30 d {fmtp(p.p_logrank_30)}\n180 d {fmtp(p.p_logrank_180)}", transform=ax.transAxes, fontsize=6.6,
                color="#30363d", va="bottom", zorder=5, bbox=dict(fc="white", ec="none", alpha=.85, pad=1.5))
        ax.set_xlim(0, 205); ax.set_ylim(ylo, 1.01); ax.set_xticks(TT); ax.tick_params(axis="x", labelbottom=False, length=3)
        if c == 0: ax.set_ylabel("Survival", fontsize=9)
        else: ax.set_yticklabels([])
        for sd in ("top", "right"): ax.spines[sd].set_visible(False)
        ax.set_title(ital(sp), fontsize=10.5, color=col, pad=4)
        ax.text(-0.16 if c == 0 else -0.06, 1.12, letter, transform=ax.transAxes, fontsize=15, fontweight="bold")
        ar = fig.add_subplot(gs[ROW[r] + 1, c]); rr = rk[rk.species == sp]
        for yi, (g, cc) in enumerate((("non-carrier", NONC), ("carrier", col))):
            q = rr[rr.group == g].set_index("time")
            for t in TT: ar.text(t, yi, f"{int(q.n_risk.get(t, 0))}", ha="center", va="center", fontsize=6.6, color=cc)
        ar.set_xlim(0, 205); ar.set_ylim(-.6, 1.6); ar.set_xticks(TT); ar.set_xticklabels([str(t) for t in TT], fontsize=7.6)
        for t in ar.get_xticklabels():
            if t.get_text() == "30": t.set_fontweight("bold")
        ar.set_yticks([0, 1]); ar.set_yticklabels(["non-carrier", "carrier"] if c == 0 else [], fontsize=6.8)
        if c == 0:
            for tl, cc in zip(ar.get_yticklabels(), (NONC, col)): tl.set_color(cc)
            ar.set_ylabel("at risk", fontsize=7.4, labelpad=2)
        ar.tick_params(axis="y", length=0, pad=15)
        for sd in ("top", "right", "left"): ar.spines[sd].set_visible(False)
        if r == 2 or (r == 1 and c == 2): ar.set_xlabel("Days from admission", fontsize=8.4)

    # ---- H: adjusted probability of death by relative abundance
    aH = fig.add_subplot(gs[3:8, 2]); order = list(SPC)
    for sp in order:
        h = H[H.species == sp]; aH.plot(h.x, h.prob, color=SPC[sp], lw=2.0)
    aH.set_ylim(0, .25); aH.set_xlim(-6, 0)
    for sd in ("top", "right"): aH.spines[sd].set_visible(False)
    aH.set_xlabel("log$_{10}$(relative abundance)", fontsize=8.4); aH.set_ylabel("Adjusted probability of death by 180 days", fontsize=9)
    aH.set_title("Adjusted probability of death\nby relative abundance", fontsize=10.5, pad=4)
    pH = H.drop_duplicates("species").set_index("species").p
    for i, sp in enumerate(order):
        y = .985 - i * .052
        aH.text(.02, y, ital(sp), transform=aH.transAxes, color=SPC[sp], fontsize=8.2, va="top", ha="left")
        aH.text(.66, y, fmtp(pH[sp]), transform=aH.transAxes, color=SPC[sp], fontsize=8.2, va="top", ha="left")
    aH.text(-0.06, 1.035, "H", transform=aH.transAxes, fontsize=15, fontweight="bold")
    fig.legend([Line2D([], [], color="#555", lw=2.4), Line2D([], [], color=NONC, lw=2.4)],
               ["carrier (relative abundance ≥ 0.1%; colour of each species)", "non-carrier"],
               loc="upper left", bbox_to_anchor=(.07, 1.0), ncol=2, frameon=False, fontsize=8.6, handlelength=1.8, columnspacing=1.6)
    fig.savefig(f"{D}/Figure3.pdf", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-h", action="store_true", help="Check the final fitted curves only")
    parser.add_argument("--work", type=Path, required=True, help="Private working directory")
    args = parser.parse_args()
    h = final_panel(args.work, list(SPC))
    print("Panel H validated: seven models, 1,534 children, 262 deaths and 501 points per curve.")
    for row in h.drop_duplicates("species").itertuples():
        print(row.species, fmtp(row.p))
    if not args.check_h:
        draw_figure(args.work, h)
        print("Wrote Figure3.pdf")
