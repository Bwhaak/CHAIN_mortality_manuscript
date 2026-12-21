"""Compact Figure 4 redraw from aggregate Table S7 extracts. No individual scores."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parents[1]
data = here / "source_data"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output_dir", type=Path)
parser.add_argument("--rerun", action="store_true", help="Read fresh estimates from output_dir")
args = parser.parse_args()
out = args.output_dir
out.mkdir(exist_ok=True, parents=True)
a, b, groups, members, pairs = [pd.read_csv(data / f"{f}.csv", keep_default_na=False)
    for f in ("4A_species", "4B_analytes", "4C_groups", "4C_members", "4D_correlations")]
if args.rerun:
    # Use the supplied tables solely for annotations and the 4D column order.
    def read_fit(name):
        return pd.read_csv(out / f"{name}.csv", keep_default_na=False)
    def categories(frame, label):
        return np.select([(frame.q < .05) & (frame.q_r < .05), frame.q < .05, frame.q_r < .05],
                         ["mortality + " + label, "mortality only", label + " only"], default="neither")
    a = read_fit("4A_species")
    a["category"] = categories(a, "proteome")
    b = read_fit("4B_analytes").merge(b[["seq_id", "target", "lysis_reference"]], on="seq_id", validate="1:1")
    b["category"] = categories(b, "gut")
    groups = read_fit("4C_groups")
    pairs = pairs[["taxon", "seq_id", "target"]].merge(read_fit("4D_correlations"),
              on=["taxon", "seq_id"], validate="1:1")
    if (len(a), len(b), len(groups), len(pairs)) != (105, 6595, 9, 220):
        raise ValueError("The rerun does not match the submitted feature set. Check estimates before plotting.")
plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": .6})
fig = plt.figure(figsize=(12, 11), layout="constrained")
grid = fig.add_gridspec(3, 2, height_ratios=[1.2, 1, 1.17], wspace=.05, hspace=.08)

def scatter_axes(ax, title, score="microbiome"):
    ax.axvline(0, color="#bfc6c8", lw=.6, zorder=-1)
    ax.axhline(0, color="#bfc6c8", lw=.6, zorder=-1)
    ax.set_xlabel("180-day mortality, baseline-adjusted Cox z")
    ax.set_ylabel("Correlation with the " + score + " score")
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold", pad=10)

for j, (d, label, score) in enumerate([(a, "A   Gut species", "proteome"), (b, "B   Plasma analytes", "microbiome")]):
    ax = fig.add_subplot(grid[0, j])
    scatter_axes(ax, label, score)
    cats = ["neither", "mortality only", ("proteome" if not j else "gut") + " only",
            "mortality + " + ("proteome" if not j else "gut")]
    for c, colour in zip(cats, ["#cad1d3", "#397aa6", "#289070", "#dc7638"]):
        g = d[d.category == c]
        ax.scatter(g.z, g.r, c=colour, s=18 if not j else 4, lw=0, alpha=.84, rasterized=bool(j),
                   label=f"{c} ({len(g):,})")
    if j == 0:
        ring = d[(d.q < .05) & (d.q_r < .05) & (d.q_mortality_30 < .05)]
        for row in ring.itertuples():
            offset = 5 if row.taxon.endswith("salivarius") else -11
            ax.annotate("L. " + row.taxon.split()[-1], (row.z, row.r), xytext=(-5,offset),
                        textcoords="offset points", ha="right", fontstyle="italic")
    else:
        ring = d[d.seq_id.isin(pairs.seq_id.unique())]
        extras = d[d.target.isin(["Plasminogen","Chondrocalcin","IGF-I","Heparin cofactor II","Gelsolin","CRP"])]
        ax.scatter(extras.z, extras.r, marker="s", label="Five selected proteins and CRP", s=21, facecolors="none", edgecolors="#77578b", lw=.7)
    ax.scatter(ring.z, ring.r, s=54 if not j else 24, facecolors="none", edgecolors="#18272d", lw=.7,
               label="Both horizons" if not j else "Top positive partners")
    ax.legend(loc="upper left", frameon=False, markerscale=1.2, fontsize=7)
    ax.margins(x=.08, y=.14)

ax = fig.add_subplot(grid[1, 0])
scatter_axes(ax, "C   Protein groups and reference groups")
ax.scatter(b.z, b.r, s=2, color="#e0e4e4", lw=0, rasterized=True)
key = fig.add_subplot(grid[1, 1])
key.axis("off")
key.set(xlim=(0, 1), ylim=(-1, 10.7))
for x, lab in zip((.06,.71,.81,.94), ("Protein group", "n", "HR", "r")):
    key.text(x, 10, lab, weight="bold")
colors = ["#ba423d","#d7812e","#964687","#3576ab","#2d8c77","#604b96","#646967","#777777","#929795","#a5a9ac"]
for i, colour in enumerate(colors):
    if i < len(groups):
        row = groups.iloc[i]
        label = row.group.replace("Reference: ", "").capitalize() if i >= 6 else row.group
        sel = b[b.seq_id.isin(members.loc[members.group == row.group, "seq_id"])]
        h, r = f"{row.hr:.2f}", f"{row.r:+.2f}"
    else:
        label = "Intracellular proteins"
        sel = b[b.lysis_reference == 1]
        h = r = "–"
    ax.scatter(sel.z, sel.r, s=13 if i < 9 else 2, color=colour, lw=0,
               alpha=.85 if i < 9 else .35, rasterized=True, zorder=3 if i < 9 else 1)
    ax.scatter(sel.z.median(), sel.r.median(), s=65, color=colour, edgecolors="white", lw=1, zorder=4)
    key.scatter(.02, 9-i, color=colour, s=36)
    for x, val in zip((.06,.71,.81,.94), (label, f"{len(sel):,}", h, r)):
        key.text(x, 9-i, val, va="center")

ax = fig.add_subplot(grid[2, :])
targets = ["Lysozyme","Lipocalin 2","CD177","IL-1 sRII","HNP-1","HNP-3","MPIF-1","MNDA",
           "Trypsin 2","PAP1","PSP","REG1B","PYY","Glucagon","TFF3","AZGP1","SCG1",
           "Stanniocalcin-1","ACBP","IGFBP-2","Renin","SEN15"]
matrix = pairs.pivot(index="taxon", columns="target", values="r").loc[pairs.taxon.unique(), targets]
assert matrix.shape == (10,22) and not matrix.isna().any().any()
limit = np.max(np.abs(matrix.to_numpy()))
im = ax.imshow(matrix, aspect="auto", cmap="RdBu_r", vmin=-limit, vmax=limit)
ax.set_xticks(range(len(targets)), [{"PAP1":"REG3A","PSP":"REG1A"}.get(t,t) for t in targets],
              rotation=45, ha="right")
ax.set_yticks(range(len(matrix)), [s[0]+". "+s.split()[-1] for s in matrix.index], fontstyle="italic")
ax.set_title("D   Species–protein correlations after covariate adjustment", loc="left", weight="bold", pad=10)
fig.colorbar(im, ax=ax, shrink=.77, label="Pearson r")
fig.savefig(out / "Figure4.pdf", dpi=250, bbox_inches="tight")
plt.close(fig)
