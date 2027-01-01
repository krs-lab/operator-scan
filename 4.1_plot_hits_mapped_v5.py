"""
Plot motif hits mapped to genes (4.0 output).

Usage:
    python3 4.1_plot_hits_mapped_v3.py [-mm {0,1,2}] -real-map mapped_real_hits_msm.tsv \
            -scr-map mapped_scr_hits_msm.tsv gene_anno_msm.gff

  -real-map  mapped hits of the real motif (1 motif, 1 genome)  -> strand plot (as before)
  -scr-map   mapped hits of the scrambled motifs                -> summary table + summary plot
  gff        annotation GFF (strongly recommended; used for the real-motif window)
  -mm N      max mismatches for hits listed on the right of the real-motif plot (default 2)

Real-motif plot (unchanged):
  * colour  = number of mismatches in the hit (0, 1, 2)
  * ring    = hit lies in the promoter window: 300 bp upstream to 10 bp downstream
              of a gene start (gene start is used as the TSS proxy)
  * y-track = strand of the associated gene (+ top, - bottom, NA middle)
  * genes of the hits in the window are listed on the right, coloured by mismatches

Scrambled-motif summary:
  one row per motif (the real motif first, then every scramble, then a scr_mean row with the
  mean per scrambled motif) with hits at 0, 1 and 2 mismatches and hits in the window. For the scrambles, "in window" = call == "upstream"
  in the mapped file (i.e. the window used by the mapping script 4.0).
  The plot shows, for each column, the distribution over the scrambles with the real
  motif marked.

Outputs:
  real:  hits_mapped_plotted.png / .pdf and <input>_window.tsv
  scr:   scr_summary.tsv and scr_summary_plot.png / .pdf
"""
import argparse
import sys
from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

UPSTREAM_MAX = 300      # bp upstream of gene start
DOWNSTREAM_MAX = 10     # bp into the gene
MAX_LIST = 10           # max genes shown in the right-hand list

parser = argparse.ArgumentParser(description="Plot real motif hits and summarise scrambled-motif controls.")
parser.add_argument("gff", nargs="?", default=None, help="annotation GFF (recommended)")
parser.add_argument("-real-map", dest="real_map", default=None, help="mapped hits TSV of the real motif")
parser.add_argument("-scr-map", dest="scr_map", default=None, help="mapped hits TSV of the scrambled motifs")
parser.add_argument("-mm", "--mismatch", type=int, default=2, choices=[0, 1, 2],
                    help="max mismatches for hits shown in the right-hand list (default 2 = all)")
args = parser.parse_args()
gff_path, MM_LIST = args.gff, args.mismatch
if not args.real_map and not args.scr_map:
    sys.exit("Error: give at least one of -real-map or -scr-map")


# ---------------------------------------------------------------
# A. REAL MOTIF: window calculation + strand plot (same as before)
# ---------------------------------------------------------------
def plot_real(tsv_path):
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
    return df


# ---------------------------------------------------------------
# B. SUMMARY TABLE (real + scrambles) AND SUMMARY PLOT
# ---------------------------------------------------------------
def count_row(motif_id, kind, d, in_window):
    mm = d["mm"].value_counts()
    mmw = d.loc[in_window, "mm"].value_counts()          # mismatch classes of the in-window hits
    return {"motif_id": motif_id, "type": kind, "hits_total": len(d),
            "hits_0mm": int(mm.get(0, 0)), "hits_1mm": int(mm.get(1, 0)),
            "hits_2mm": int(mm.get(2, 0)), "hits_in_window": int(in_window.sum()),
            "hits_in_window_0mm": int(mmw.get(0, 0)), "hits_in_window_1mm": int(mmw.get(1, 0)),
            "hits_in_window_2mm": int(mmw.get(2, 0))}


rows = []
real_df = None
if args.real_map:
    real_df = plot_real(args.real_map)
    for mid, d in real_df.groupby("motif_id") if "motif_id" in real_df.columns else [("real", real_df)]:
        rows.append(count_row(mid, "real", d, d["in_window"]))
    if len(rows) > 1:
        print("WARNING: -real-map holds more than one motif_id; one row per motif_id is listed.")

if args.scr_map:
    scr = pd.read_csv(args.scr_map, sep="\t")
    for col in ("mm", "call", "motif_id"):
        if col not in scr.columns:
            sys.exit(f"Error: no '{col}' column found in {args.scr_map}.")
    scr["in_window"] = scr["call"].eq("upstream")
    for mid, d in scr.groupby("motif_id", sort=True):
        rows.append(count_row(mid, "scr", d, d["in_window"]))

    table = pd.DataFrame(rows)
    s = table[table["type"] == "scr"]
    # last row of the table = mean per scrambled motif
    mean_row = {"motif_id": "scr_mean", "type": "scr_mean"}
    for col in ("hits_total", "hits_0mm", "hits_1mm", "hits_2mm", "hits_in_window",
                "hits_in_window_0mm", "hits_in_window_1mm", "hits_in_window_2mm"):
        mean_row[col] = round(float(s[col].mean()), 2)
    table_out = pd.concat([table.astype(object), pd.DataFrame([mean_row]).astype(object)],
                          ignore_index=True)   # object dtype keeps counts as integers
    table_out.to_csv("scr_summary.tsv", sep="\t", index=False)
    print(f"\nSummary table written to scr_summary.tsv ({len(table_out)} rows, last row = scr_mean)")
    print(f"Scrambles with at least one hit: {len(s)} (scrambles with zero hits are not in the mapped file)")
    def block(col):
        v = s[col]
        return (f"{v.mean():>7.2f}{v.median():>8g}{v.min():>6g}{v.max():>6g}")

    print(f"\nHits per scrambled motif ({len(s)} scrambles with at least one hit)\n")
    print(f"{'':<12} |{'TOTAL HITS':^28}|{f'IN WINDOW (-{UPSTREAM_MAX}..+{DOWNSTREAM_MAX})':^28}")
    stat_hdr = f"{'mean':>7}{'median':>8}{'min':>6}{'max':>6}"
    print(f"{'mismatches':<12} |{stat_hdr} |{stat_hdr}")
    print("-" * 13 + "+" + "-" * 28 + "+" + "-" * 28)
    for label, tot_col, win_col in (("0 mm", "hits_0mm", "hits_in_window_0mm"),
                                    ("1 mm", "hits_1mm", "hits_in_window_1mm"),
                                    ("2 mm", "hits_2mm", "hits_in_window_2mm"),
                                    ("all (0-2 mm)", "hits_total", "hits_in_window")):
        print(f"{label:<12} |{block(tot_col)} |{block(win_col)}")

    panels = [("hits_0mm", "0 mismatches"), ("hits_1mm", "1 mismatch"),
              ("hits_2mm", "2 mismatches"), ("hits_in_window", f"in -{UPSTREAM_MAX}..+{DOWNSTREAM_MAX} bp window")]
    real_rows = table[table["type"] == "real"]
    fig, axes = plt.subplots(1, 4, figsize=(16, 4), constrained_layout=True)
    for axp, (col, title) in zip(axes, panels):
        v = s[col].to_numpy()
        lo = min(v.min(), real_rows[col].min() if len(real_rows) else v.min())
        hi = max(v.max(), real_rows[col].max() if len(real_rows) else v.max())
        bins = np.arange(lo - 0.5, hi + 1.5, max(1, int(np.ceil((hi - lo + 1) / 40))))
        axp.hist(v, bins=bins, color="#9e9e9e", edgecolor="white")
        axp.axvline(np.median(v), color="black", linestyle="--", linewidth=1,
                    label=f"scramble median ({np.median(v):g})")
        axp.axvline(np.mean(v), color="#1f77b4", linestyle=":", linewidth=1.5,
                    label=f"scramble mean ({np.mean(v):.2f})")
        note = ""
        if len(real_rows):
            rv = int(real_rows[col].iloc[0])
            axp.axvline(rv, color="#d62728", linewidth=2, label=f"real ({rv})")
            note = f"{int((v >= rv).sum())} of {len(v)} scrambles >= real"
        axp.set_title(title + (f"\n{note}" if note else ""), fontsize=10)
        axp.set_xlabel("hits per motif")
        axp.legend(frameon=False, fontsize=8)
        for side in ("top", "right"):
            axp.spines[side].set_visible(False)
    axes[0].set_ylabel("number of scrambled motifs")
    fig.suptitle(f"Real motif vs scrambled controls (n={len(s)} scrambles with >=1 hit)")
    plt.savefig("scr_summary_plot.png", dpi=300)
    plt.savefig("scr_summary_plot.pdf")
