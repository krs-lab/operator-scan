"""Plot motif match counts across 0, 1, and 2 mismatches for any hits TSV."""

import argparse
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SPECIES_LABELS = {
    "Mycobacterium tuberculosis H37Rv": "Mtb (H37Rv)",
    "Mycolicibacterium smegmatis MC2 155": "Msm (MC2 155)",
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hits_tsv", help="Path to hits TSV")
    parser.add_argument(
        "-o",
        "--output",
        default="motif_matches_by_mismatch.png",
        help="Output image path (default: motif_matches_by_mismatch.png)",
    )
    args = parser.parse_args()

    df = pd.read_csv(args.hits_tsv, sep="\t")
    df["mismatches"] = pd.to_numeric(df["mismatches"], errors="raise")
    df["organism"] = df["species"].map(SPECIES_LABELS).fillna(df["species"])

    organisms = list(dict.fromkeys(df["organism"]))
    mismatch_levels = [0, 1, 2]

    counts = (
        df[df["mismatches"].isin(mismatch_levels)]
        .groupby(["organism", "mismatches"])
        .size()
        .unstack(fill_value=0)
        .reindex(index=organisms, columns=mismatch_levels, fill_value=0)
    )

    x = np.arange(len(mismatch_levels))
    n_orgs = max(1, len(organisms))
    width = min(0.35, 0.8 / n_orgs)

    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    all_bars = []
    for i, org in enumerate(organisms):
        offset = (i - (n_orgs - 1) / 2) * width
        bars = ax.bar(x + offset, counts.loc[org], width, label=org)
        all_bars.append(bars)

    for bars in all_bars:
        for bar in bars:
            height = bar.get_height()
            ax.annotate(
                f"{int(height)}",
                xy=(bar.get_x() + bar.get_width() / 2, height),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=9,
            )

    ax.set_title("Motif Matches by Mismatch Count (CGTCAACNNNNNGTTGACG)")
    ax.set_xlabel("Mismatches")
    ax.set_ylabel("Number of matches")
    ax.set_xticks(x)
    ax.set_xticklabels([str(m) for m in mismatch_levels])
    ax.set_ylim(0, max(1, counts.values.max() * 1.15))
    ax.legend(frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    plt.savefig(args.output, dpi=300)


if __name__ == "__main__":
    main()
