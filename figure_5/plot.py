"""Figure 5. Weighted carrier comparisons and unweighted four-state survival."""
import sys
import os, pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def ital(sp):
    return "$\\it{" + sp.replace(" ", "\\ ").replace("_", "\\_") + "}$"


IN = OUT = sys.argv[1]
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "mathtext.fontset": "custom", "mathtext.cal": "DejaVu Sans", "mathtext.rm": "DejaVu Sans", "mathtext.it": "DejaVu Sans:italic", "mathtext.bf": "DejaVu Sans:bold", "font.size": 5.6, "axes.linewidth": .55,
                     "xtick.major.width": .55, "ytick.major.width": .55,
                     "xtick.major.size": 2.0, "ytick.major.size": 2.0,
                     "xtick.major.pad": 1.6, "ytick.major.pad": 1.6,
                     "xtick.labelsize": 5.0, "ytick.labelsize": 5.0})

d    = pd.read_csv(f"{IN}/species_panel.tsv", sep="\t")
km   = pd.read_csv(f"{IN}/km_curves.tsv", sep="\t")
risk = pd.read_csv(f"{IN}/km_numbers_at_risk.tsv", sep="\t")

HZ = 180
KMPROG = "High-risk host response"            # the state definition drawn in panel b
PROGS  = ["High-risk host response", "Protective host response"]
HEAD   = {"High-risk host response": "High adverse-response score",
          "Protective host response": "Low protective-response score"}
SUBL   = {"High-risk host response": "upper half of the adverse-response score",
          "Protective host response": "lower half of the protective-response score"}
# Panel b pairs: mortality lactobacilli / C. jejuni + K. pneumoniae / protective taxa.
SHOW   = ["L. salivarius", "L. fermentum", "C. jejuni", "K. pneumoniae",
          "P. copri", "F. longum"]
assert set(d.weighting) == {"twostage"}, set(d.weighting)   # weighted as Figure 4
d  = d[d.threshold == 0.001]
dA = d[d.horizon == HZ]
dK = d[d.horizon == 180]
assert set(SHOW) <= set(dA.species), sorted(set(SHOW) - set(dA.species))
grp   = dA.drop_duplicates("species").set_index("species").group.to_dict()
ypos  = {sp: len(SHOW) - 1 - i for i, sp in enumerate(SHOW)}

COL = {"mortality-associated": "#b03a2e", "Enterobacteriaceae": "#5b6670",
       "survival-associated": "#1f6f8b"}
ADJ = [("baseline", "o", +.19, 1.0), ("extended", "D", -.19, .72)]
SC  = {"neither": "#4a9fd4", "carriage only": "#2e8b6f",
       "host state only": "#e0a615", "both": "#c0392b"}
LBL = {"neither": "neither", "carriage only": "carriage only",
       "host state only": "adverse host state only", "both": "both"}
RLBL = {"neither": "neither", "carriage only": "carriage", "host state only": "host state",
        "both": "both"}

fig = plt.figure(figsize=(5.84, 9.00))
gsT = fig.add_gridspec(1, 3, left=.125, right=.988, top=.945, bottom=.808, wspace=.16)
gsB = fig.add_gridspec(8, 2, left=.105, right=.988, top=.725, bottom=.075, wspace=.12,
                       hspace=.14, height_ratios=[3.2, 1.05, .62, 3.2, 1.05, .62, 3.2, 1.05])
KMROW = [0, 3, 6]                               # survival rows; risk tables sit one row below
NCOL  = 2

def dot(ax, x, lo, hi, sp, p, mk, off, al):
    y, c = ypos[sp] + off, COL[grp[sp]]
    ax.plot([lo, hi], [y, y], color=c, lw=1.0, alpha=al, solid_capstyle="round", zorder=2)
    ax.plot(x, y, mk, ms=(3.4 if mk == "o" else 3.0), zorder=3, alpha=al, mfc=c, mec=c, mew=.5)
    if p is not None and p < .05:
        ax.text(min(hi * 1.07, 7.4), y, "*", color=c, alpha=al, va="center", ha="left",
                fontsize=6.4)

def frame(ax, first):
    ax.set_xscale("log"); ax.set_xlim(.20, 8.6)       # weighted (robust) CIs reach ~5.7
    ax.set_xticks([.25, .5, 1, 2, 4]); ax.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
    ax.set_yticks(range(len(SHOW)))
    ax.set_yticklabels([ital(s) for s in SHOW][::-1] if first else [])
    ax.set_ylim(-.7, len(SHOW) - .3)
    ax.axvline(1, color="#9aa3ad", lw=.6, ls="--", zorder=0)
    for sd in ("top", "right"): ax.spines[sd].set_visible(False)

# ---- a1 carriage alone
ax = fig.add_subplot(gsT[0, 0])
for adj, mk, off, al in ADJ:
    m0 = dA[(dA.programme == KMPROG) & (dA.adjustment == adj)].set_index("species")
    for sp in SHOW:
        r = m0.loc[sp]; dot(ax, r.HR_marginal, r.mlo, r.mhi, sp, r.p_marginal, mk, off, al)
frame(ax, True)
ax.set_title("Species carriage alone", fontsize=6.0, pad=3)
ax.set_xlabel(f"HR, carriers vs non-carriers, {HZ} d\nall children", fontsize=5.2, labelpad=2)
ax.text(-0.52, 1.14, "A", transform=ax.transAxes, fontsize=8.5, fontweight="bold")

# ---- a2-a3 carriage within the adverse-host state
for j, pn in enumerate(PROGS):
    ax = fig.add_subplot(gsT[0, j + 1])
    for adj, mk, off, al in ADJ:
        s = dA[(dA.programme == pn) & (dA.adjustment == adj)].set_index("species")
        for sp in SHOW:
            r = s.loc[sp]; dot(ax, r.HR_within, r.wlo, r.whi, sp, r.p_within, mk, off, al)
    frame(ax, False)
    ax.set_title(HEAD[pn], fontsize=6.0, pad=3)
    ax.set_xlabel(f"HR, carriers vs non-carriers, {HZ} d\n{SUBL[pn]}", fontsize=5.2, labelpad=2)

# ---- b four-state Kaplan-Meier with numbers at risk
k  = km[(km.horizon == 180) & (km.programme == KMPROG)]
rk = risk[(risk.horizon == 180) & (risk.programme == KMPROG)]
TT = [0, 30, 60, 90, 120, 150, 180]
assert sorted(rk.time.unique().tolist()) == TT
ylo = np.floor((k[k.species.isin(SHOW)].surv.min() - .04) * 10) / 10
for n, sp in enumerate(SHOW):
    row, col = KMROW[n // NCOL], n % NCOL
    ax = fig.add_subplot(gsB[row, col]); s = k[k.species == sp]
    r180 = rk[(rk.species == sp) & (rk.time == 180)].set_index("state")
    ends = []
    for st in SC:
        g = s[s.state == st].sort_values("time")
        if g.empty: continue
        t = np.r_[0, g.time.values]; v = np.r_[1, g.surv.values]
        # km_curves.tsv holds event times only: carry the last step on to day 180 while
        # children remain under follow-up, so curves stop where follow-up stops, not at
        # the last death
        if st in r180.index and r180.loc[st, "n_risk"] > 0 and t[-1] < 180:
            assert abs(r180.loc[st, "surv"] - v[-1]) < 1e-9, (sp, st)
            t = np.r_[t, 180]; v = np.r_[v, v[-1]]
        ax.step(t, v, where="post", color=SC[st], lw=1.0)
        s180 = float(r180.loc[st, "surv"])
        ends.append([s180, s180, SC[st]])             # [true value, label y, colour]
    ends.sort(key=lambda e: -e[0])                    # nudge label POSITION only
    for i in range(1, len(ends)):
        if ends[i - 1][1] - ends[i][1] < .036: ends[i][1] = ends[i - 1][1] - .036
    for true_v, yl, c in ends:
        ax.text(183, yl, f"{100 * true_v:.0f}%", color=c, fontsize=5.2, va="center", ha="left")
    ax.axvline(30, color="#9aa3ad", lw=.6, ls="--", zorder=0)        # day 30, as in Figure 3
    txt = ["HR within adverse host state"]
    for lab, src in (("30 d", d[d.horizon == 30]), ("180 d", d[d.horizon == 180])):
        r  = src[(src.programme == KMPROG) & (src.species == sp) &
                 (src.adjustment == "baseline")].iloc[0]
        pw = "p<0.001" if r.p_within < .001 else f"p={r.p_within:.3f}"
        txt.append(f"{lab:>5}  {r.HR_within:.2f} ({r.wlo:.2f}–{r.whi:.2f})  {pw}")
    ax.text(.03, .04, "\n".join(txt), transform=ax.transAxes, fontsize=5.0,
            color="#1b1f23", va="bottom", zorder=5, linespacing=1.30,
            bbox=dict(fc="white", ec="#d0d7de", lw=.4, alpha=.94, pad=1.8))
    ax.set_xlim(0, 205); ax.set_ylim(ylo, 1.01)
    ax.set_xticks(TT); ax.tick_params(axis="x", labelbottom=False, length=3)
    if col == 0: ax.set_ylabel("Survival", fontsize=5.6, labelpad=2)
    else: ax.set_yticklabels([])
    for sd in ("top", "right"): ax.spines[sd].set_visible(False)
    ax.set_title(ital(sp), fontsize=6.0, color=COL[grp[sp]], pad=2.5)
    if n == 0:
        ax.text(-0.16, 1.16, "B", transform=ax.transAxes, fontsize=8.5, fontweight="bold")

    # numbers at risk, aligned to the survival axis above
    ar = fig.add_subplot(gsB[row + 1, col]); r = rk[rk.species == sp]
    states = list(SC)[::-1]                        # 'both' at the bottom
    for yi, st in enumerate(states):
        rr = r[r.state == st].set_index("time")
        for t in TT:
            v = int(rr.n_risk.get(t, 0)) if t in rr.index else 0
            ar.text(t, yi, f"{v}", ha="center", va="center", fontsize=5.0, color=SC[st])
    ar.set_xlim(0, 205); ar.set_ylim(-.6, len(states) - .4)
    ar.set_xticks(TT)
    ar.set_xticklabels([("30" if t == 30 else str(t)) for t in TT], fontsize=5.0)
    for t in ar.get_xticklabels():
        if t.get_text() == "30": t.set_fontweight("bold")
    ar.set_yticks(range(len(states)))
    ar.set_yticklabels([RLBL[s] for s in states] if col == 0 else [], fontsize=5.0)
    if col == 0:
        for tl, st in zip(ar.get_yticklabels(), states): tl.set_color(SC[st])
        ar.set_ylabel("at risk", fontsize=5.0, labelpad=1.5)
    ar.tick_params(axis="y", length=0, pad=9)
    for sd in ("top", "right", "left"): ar.spines[sd].set_visible(False)
    if n + NCOL >= len(SHOW):
        ar.set_xlabel("Days from admission", fontsize=5.2, labelpad=2)

# key to the four admission states, above panel b
fig.legend([Line2D([], [], color=SC[s], lw=1.4) for s in SC], [LBL[s] for s in SC],
           loc="upper left", bbox_to_anchor=(.105, .772), ncol=4, frameon=False,
           fontsize=5.4, handlelength=1.5, columnspacing=1.2,
           title="admission state (carriage × adverse-response score):", title_fontsize=5.4,
           alignment="left")

fig.legend([Line2D([], [], color=COL["mortality-associated"], lw=1.5),
            Line2D([], [], color=COL["Enterobacteriaceae"], lw=1.5),
            Line2D([], [], color=COL["survival-associated"], lw=1.5),
            Line2D([], [], color="#555", lw=1.0, marker="o", ms=3.4, mfc="#555", mec="#555"),
            Line2D([], [], color="#555", lw=1.0, marker="D", ms=3.0, mfc="#555", mec="#555",
                   alpha=.72)],
           ["mortality-associated", "Enterobacteriaceae (K. pneumoniae)",
            "survival-associated", "baseline adjustment", "extended adjustment"],
           loc="upper left", bbox_to_anchor=(.125, .982), ncol=5, frameon=False,
           fontsize=5.4, handlelength=1.4, columnspacing=1.1)

nobs = int(rk[(rk.species == SHOW[0]) & (rk.time == 0)].n_risk.sum())
assert nobs == 949, nobs

fig.savefig(f"{OUT}/Figure5.pdf", dpi=450, bbox_inches="tight", pad_inches=.02)
plt.close(fig)
