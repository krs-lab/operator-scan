"""
Plot motif hit positions from mapped_hits.tsv, split by gene strand.

  * colour  = number of mismatches in the hit (0, 1, 2)
  * ring    = hit lies in the promoter window: 300 bp upstream to 10 bp downstream
              of a gene start (gene start is used as the TSS proxy)
  * y-track = strand of the associated gene (+ top, - bottom, NA middle)
  * genes of the hits in the window are listed on the right, coloured by mismatches

Usage:
    python 4.1_plot_hits_mapped_v2.py mapped_hits_msm_v1.tsv annotation.gff
    python 4.1_plot_hits_mapped_v2.py mapped_hits_msm_v1.tsv annotation.gff -mm 1

-mm / --mismatch N : only hits with <= N mismatches are listed on the right
(default 2 = all). At most 10 are listed (fewest mismatches first, then by position);
the header says how many were left out. The plot itself still shows every hit.

The GFF is strongly recommended. Your mapped table only knows about hits up to
300 bp upstream, so the "+10 bp into the gene" part of the window (and the strand
of hits inside genes) can only be worked out from the GFF. Without the GFF the
script still runs, but treats the table's "upstream" calls as the window.

Outputs: hits_mapped_plotted.png / .pdf and <input>_window.tsv (the table plus
window columns).
"""
import argparse
import sys
from collections import defaultdict

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

UPSTREAM_MAX = 300      # bp upstream of gene start
DOWNSTREAM_MAX = 10     # bp into the gene
MAX_LIST = 10           # max genes shown in the right-hand list

parser = argparse.ArgumentParser(description="Plot mapped motif hits by gene strand.")
parser.add_argument("tsv", nargs="?", default="mapped_hits_msm_v1.tsv", help="mapped hits TSV")
parser.add_argument("gff", nargs="?", default=None, help="annotation GFF (recommended)")
parser.add_argument("-mm", "--mismatch", type=int, default=2, choices=[0, 1, 2],
                    help="max mismatches for hits shown in the right-hand list (default 2 = all)")
args = parser.parse_args()
tsv_path, gff_path, MM_LIST = args.tsv, args.gff, args.mismatch
df = pd.read_csv(tsv_path, sep="\t")

for col in ("record", "start", "end", "mm", "gene_strand", "call"):
    if col not in df.columns:
        sys.exit(f"Error: no '{col}' column found in the TSV.")

# ---------------------------------------------------------------
# 1. Work out which hits are in the -300..+10 window
# ---------------------------------------------------------------
df["window_gene"] = df.get("gene", pd.Series(index=df.index, dtype=object))
df["window_name"] = df.get("name", pd.Series(index=df.index, dtype=object))
df["window_dist"] = pd.NA     # distance hit edge -> gene start (+ = upstream, - = into gene)
df["strand"] = df["gene_strand"]

if gff_path:
    genes = defaultdict(list)
    with open(gff_path, encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(f) < 9 or f[2] != "gene":
                continue
            attrs = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            genes[f[0]].append({
                "start": int(f[3]), "end": int(f[4]), "strand": f[6],
                "locus_tag": attrs.get("locus_tag", ""),
                "name": attrs.get("Name", attrs.get("gene", "")),
            })

    in_window = []
    for i, r in df.iterrows():
        best, overlap = None, None
        for g in genes.get(r["record"], []):
            # distance from the hit edge nearest the gene start, along the gene's strand
            d = (g["start"] - r["end"]) if g["strand"] == "+" else (r["start"] - g["end"])
            if -DOWNSTREAM_MAX <= d <= UPSTREAM_MAX:
                if best is None or abs(d) < abs(best[0]):
                    best = (d, g)
            elif r["start"] <= g["end"] and r["end"] >= g["start"]:
                overlap = g
        if best:
            d, g = best
            in_window.append(True)
            df.loc[i, "window_dist"] = d
            df.loc[i, "window_gene"] = g["locus_tag"]
            df.loc[i, "window_name"] = g["name"]
            df.loc[i, "strand"] = g["strand"]
        else:
            in_window.append(False)
            df.loc[i, "window_gene"] = ""
            # hit inside a gene: give it that gene's strand
            df.loc[i, "strand"] = overlap["strand"] if overlap else pd.NA
    df["in_window"] = in_window
else:
    print("WARNING: no GFF given. Window = the table's 'upstream' calls (<=300 bp); "
          "hits within the first 10 bp of a gene are missed and hits inside genes have no strand.")
    df["in_window"] = df["call"].eq("upstream")
    df["window_dist"] = df.get("dist")

df.assign(tss_window=df["in_window"].map({True: "yes", False: "no"})).drop(
    columns=["in_window"]).to_csv(tsv_path.rsplit(".", 1)[0] + "_window.tsv", sep="\t", index=False)

# ---------------------------------------------------------------
# 2. Plot
# ---------------------------------------------------------------
pos_col = "start"
y_of = {"+": 1, "-": -1}
df["y"] = df["strand"].map(y_of).fillna(0)

mm_style = {            # colour, marker size, label
    0: ("#2ca02c", 110, "0 mismatches"),
    1: ("#ff7f0e", 70, "1 mismatch"),
    2: ("#9467bd", 35, "2 mismatches"),
}

win = df[df["in_window"]]
win_all = win[win["mm"] <= MM_LIST]
win_sorted = win_all.sort_values(["mm", pos_col]).head(MAX_LIST)   # best hits first
n_list, n_total = len(win_sorted), len(win_all)

fig_h = max(4.8, 3.2 + 0.2 * n_list)          # figure height follows the list length
fig, (ax, ax_list) = plt.subplots(1, 2, figsize=(15, fig_h), gridspec_kw={"width_ratios": [4, 1.15]})
ax_list.axis("off")
for y in (1, 0, -1):
    ax.axhline(y, color="#e5e5e5", linewidth=0.6, zorder=0)

# draw 2-mismatch first so the rarer 0/1-mismatch hits sit on top
for mm in (2, 1, 0):
    color, size, label = mm_style[mm]
    sub = df[df["mm"] == mm]
    ax.scatter(sub[pos_col], sub["y"], c=color, s=size, alpha=0.9 if mm < 2 else 0.6,
               edgecolors="none", zorder=3 + (2 - mm), label=f"{label} (n={len(sub)})")

# ring = in the -300..+10 window
ax.scatter(win[pos_col], win["y"], facecolors="none", edgecolors="black",
           s=170, linewidths=1.2, zorder=6,
           label=f"in -{UPSTREAM_MAX}..+{DOWNSTREAM_MAX} bp window (n={len(win)})")

# list of the genes mapped in the window (right), coloured by mismatches
axes_h_in = fig_h * 0.85                       # approx. height of the list panel in inches
step = 0.20 / axes_h_in                        # 0.2 inch per line
y0 = 1 - 1.45 / axes_h_in                      # start below the legend
header = f"Hits in window, <={MM_LIST} mm (n={n_total})"
if n_total > n_list:
    header += f"\nshowing {n_list} of {n_total}"
ax_list.text(0, y0, header, transform=ax_list.transAxes, fontsize=9, fontweight="bold", va="top")
y_first = y0 - (0.42 if n_total > n_list else 0.25) / axes_h_in * 1.0
for k, r in enumerate(win_sorted.itertuples()):
    locus = r.window_gene if isinstance(r.window_gene, str) else ""
    nm = r.window_name if isinstance(r.window_name, str) and r.window_name not in ("", locus) else ""
    text = f"{locus} ({nm})" if nm else locus
    ax_list.text(0, y_first - k * step, f"{text}  [{r.mm} mm]", transform=ax_list.transAxes,
                 fontsize=9, va="top", color=mm_style[r.mm][0])

counts = df["strand"].value_counts(dropna=True)
n_na = int(df["strand"].isna().sum())
ax.set_yticks([1, 0, -1])
ax.set_yticklabels([f"+ strand gene (n={counts.get('+', 0)})",
                    f"NA: no gene strand (n={n_na})",
                    f"- strand gene (n={counts.get('-', 0)})"])
ax.set_ylim(-1.6, 1.6)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
ax.set_xlabel("Genomic Position (Mb)")
ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 1e6:g}"))
ax.set_ylabel("Gene Strand")
ax.set_title("Motif Hit Positions by Gene Strand")
ax.grid(axis="x", alpha=0.3)
handles, labels = ax.get_legend_handles_labels()
ax_list.legend(handles, labels, loc="upper left", bbox_to_anchor=(0, 1.02), frameon=False)

plt.tight_layout()
plt.savefig("hits_mapped_plotted.png", dpi=300)
plt.savefig("hits_mapped_plotted.pdf")

print(f"Total hits: {len(df)}")
print(pd.crosstab(df["mm"], df["in_window"].map({True: "in window", False: "outside"}), margins=True))
print(df["strand"].fillna("NA").value_counts().to_string())
