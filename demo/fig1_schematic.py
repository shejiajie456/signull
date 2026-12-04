"""Figure 1: what Signull does."""
import pathlib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = pathlib.Path(__file__).resolve().parent / "out4"; OUT.mkdir(exist_ok=True, parents=True)

fig, ax = plt.subplots(figsize=(11, 4.6))
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")

INK = "#1f2d3d"; GREY = "#e9eef2"; ACC = "#c0392b"

def box(x, y, w, h, text, fc=GREY, ec=INK, fs=8.5, bold=False, color=INK):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.2",
                                fc=fc, ec=ec, lw=1.0))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs, color=color,
            fontweight="bold" if bold else "normal", linespacing=1.35)

def arrow(x1, y1, x2, y2, color=INK, style="-|>", lw=1.1, ls="-"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style, mutation_scale=11,
                                 lw=lw, color=color, linestyle=ls, shrinkA=0, shrinkB=0))

# stage labels
for x, lab in [(3, "input"), (30, "screen"), (56, "competitive null"), (79, "output")]:
    ax.text(x, 95, lab, fontsize=8, color="#7f8c8d", style="italic")

# inputs
box(2, 62, 21, 15, "expression\n636 lines × 5,750 genes")
box(2, 38, 21, 15, "response\n1,487 compounds")
box(2, 12, 21, 15, "query gene set\nk genes", fc="#f6e7e4", ec=ACC)

# screen
box(29, 50, 22, 27, "Spearman, pairwise-complete\nBH-FDR\n\n8.5 million tests\nin 3.4 s", fs=8.2)
arrow(23.6, 69, 28.2, 66)
arrow(23.6, 45.5, 28.2, 57)

# null
box(56, 62, 21, 15, "B random sets of size k\nmatched on expression")
box(56, 38, 21, 15, "rerun the whole screen\non each, FDR included")
box(56, 14, 21, 15, "null distribution\nof the summary")
arrow(24.4, 19.5, 55.2, 19.5, color=ACC)
arrow(51.6, 63.5, 55.2, 68)
arrow(66.5, 61.4, 66.5, 53.6)
arrow(66.5, 37.4, 66.5, 29.6)

# outputs
box(81, 62, 17, 15, "empirical p\nz, inflation")
box(81, 38, 17, 15, "attenuation\nafter a covariate")
box(81, 14, 17, 15, "HTML report\n+ TSV tables")
arrow(77.6, 68.5, 80.4, 68.5)
arrow(77.6, 21.5, 80.4, 21.5)

ax.text(50, 4, "the comparison that a gene-phenotype screen implies and does not run",
        ha="center", fontsize=8.5, color="#7f8c8d", style="italic")

fig.tight_layout()
fig.savefig(OUT / "fig1_workflow.png", dpi=220, bbox_inches="tight")
print("saved")
