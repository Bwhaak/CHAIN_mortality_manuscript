"""Figure 1C–H from the controlled TaxUMAP display table."""
from pathlib import Path
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, Normalize
from matplotlib.lines import Line2D

if len(sys.argv) != 2:
    raise SystemExit("Usage: python figure_1/plot.py PRIVATE_FIGURE_1_OUTPUT_DIRECTORY")
OUT = Path(sys.argv[1])
tx = pd.read_csv(OUT / "fig1_taxumap.tsv", sep="\t")
if len(tx) != 1533 or tx.isna().any().any():
    raise ValueError("Expected 1,533 complete observations.")
fig = plt.figure(figsize=(16, 9.2))
from matplotlib import font_manager
family = "FreeSans" if any(f.name == "FreeSans" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": [family],
                     "mathtext.fontset":"custom", "mathtext.rm":family, "mathtext.it":family + ":italic",
                     "mathtext.bf":family + ":bold", "mathtext.cal":family, "font.size":9, "axes.linewidth":.8})
PHY = [("Pseudomonadota", "#f4a582"), ("Bacteroidota", "#ca0020"), ("Actinomycetota", "#80cdc1"), ("Bacillota", "#0571b0"), ("Bacillota_A", "#238b45"), ("Other", "#bdbdbd")]
GEN = [("Escherichia", "#ff7f00"), ("Klebsiella", "#ff8c00"), ("Campylobacter_D", "#fdbf6f"), ("Bacteroides", "#91003f"), ("Parabacteroides", "#e7298a"),
       ("Prevotella", "#d4b9da"), ("Phocaeicola", "#ca0020"), ("Bifidobacterium", "#80cdc1"), ("Enterococcus_B", "#d0d1e6"), ("Streptococcus", "#a6bddb"),
       ("Lactobacillus", "#0571b0"), ("Ligilactobacillus", "#034e7b"), ("Limosilactobacillus", "#00008b"), ("Agathobacter", "#238b45"), ("Blautia_A", "#41ab5d"),
       ("Veillonella", "#90ee90"), ("Megamonas", "#238b45"), ("Other", "#bdbdbd")]
gsC = fig.add_gridspec(2, 3, left=.045, right=.905, top=.94, bottom=.07, wspace=.62, hspace=.22)
def base(ax, L, xl=True):
    for sd in ("top", "right"): ax.spines[sd].set_visible(False)
    ax.set_xlabel("TaxUMAP 1", fontsize=8.6); ax.set_ylabel("TaxUMAP 2", fontsize=8.6); ax.tick_params(labelsize=7.6)
    ax.text(-.14, 1.04, L, transform=ax.transAxes, fontsize=17, fontweight="bold")
def cat(ax, col, pal, title, L, italic=False, labels=None):
    if not set(tx[col].astype(str)).issubset(dict(pal)):
        raise ValueError("Unexpected categories in " + col)
    for name, c in pal:
        d = tx[tx[col].astype(str) == name]; ax.scatter(d.taxumap1, d.taxumap2, s=7, color=c, lw=0, alpha=.85)
    h = [Line2D([], [], marker="o", ls="", ms=5, mfc=c, mec=c) for _, c in pal]
    lab = [labels.get(n, n) if labels else n for n, _ in pal]
    if italic: lab = [("$\\it{" + l.replace("_", "\\_") + "}$") if l != "Other" else l for l in lab]
    ax.legend(h, lab, title=title, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=7.4, title_fontsize=8.2, alignment="left", handletextpad=.3, labelspacing=.35)
    base(ax, L)
def cont(ax, col, cmap, norm, title, L):
    d = tx.dropna(subset=[col]).sort_values(col)
    sc = ax.scatter(d.taxumap1, d.taxumap2, c=d[col], cmap=cmap, norm=norm, s=7, lw=0)
    cax = ax.inset_axes([1.04, .45, .045, .5]); cb = fig.colorbar(sc, cax=cax); cb.ax.tick_params(labelsize=7, length=2); cb.outline.set_linewidth(.5)
    cax.set_title(title, fontsize=8.2, loc="left", pad=6); base(ax, L)
cat(fig.add_subplot(gsC[0, 0]), "phylum", PHY, "Phylum", "C")
cat(fig.add_subplot(gsC[0, 1]), "genus", GEN, "Genus", "D", italic=True)
cont(fig.add_subplot(gsC[0, 2]), "Shannon", plt.get_cmap("viridis"), Normalize(tx.Shannon.min(), tx.Shannon.max()), "Diversity\n(Shannon)", "E")
cont(fig.add_subplot(gsC[1, 0]), "age_adm", LinearSegmentedColormap.from_list("age", ["#91003f", "#ffffff", "#01665e"]),
     TwoSlopeNorm(vmin=tx.age_adm.min(), vcenter=12, vmax=tx.age_adm.max()), "Age\n(months)", "F")
tx["bf"] = tx.breast_feeding_adm.map({0: "No", 1: "Yes"})
cat(fig.add_subplot(gsC[1, 1]), "bf", [("No", "#41b6c4"), ("Yes", "#f4a582")], "Breastfeeding", "G")
cont(fig.add_subplot(gsC[1, 2]), "muac_adm", LinearSegmentedColormap.from_list("muac", ["#9b2226", "#f7f7f7", "#081d58"]),
     TwoSlopeNorm(vmin=tx.muac_adm.min(), vcenter=12, vmax=tx.muac_adm.max()), "MUAC\n(cm)", "H")
fig.savefig(OUT / "Figure1C-H.pdf", bbox_inches="tight")
plt.close(fig)
