import csv
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = ROOT / "data" / "processed" / "brca_vcv_outcome_summary.csv"
OUTPUT_DIR = ROOT / "figures"

GENES = ["BRCA1", "BRCA2"]

OUTCOMES = [
    "discordant_in_at_least_one_condition",
    "no_discordance_observed_in_assessable_conditions",
    "not_assessable",
]

LABELS = [
    "Discordant in at least\none condition",
    "No discordance observed\nin assessable conditions",
    "Not assessable",
]


def load_data():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Dataset not found: {INPUT_FILE}")

    with open(INPUT_FILE, newline="", encoding="utf-8-sig") as file:
        rows = list(csv.DictReader(file))

    if not rows:
        raise ValueError("The dataset is empty.")

    return rows


def analyse_outcomes(rows):
    counts = Counter()
    totals = Counter()
    seen_vcvs = set()

    for row in rows:
        gene = row["gene"].strip()
        vcv = row["vcv"].strip()
        outcome = row["vcv_outcome"].strip()

        if gene not in GENES:
            raise ValueError(f"Unexpected gene: {gene}")

        if outcome not in OUTCOMES:
            raise ValueError(f"Unexpected outcome: {outcome}")

        if not vcv:
            raise ValueError("A VCV accession is missing.")

        if (gene, vcv) in seen_vcvs:
            raise ValueError(f"Duplicate VCV found: {gene}, {vcv}")

        seen_vcvs.add((gene, vcv))

        counts[(gene, outcome)] += 1
        totals[gene] += 1

    for gene in GENES:
        if totals[gene] != 400:
            raise ValueError(
                f"Expected 400 VCVs for {gene}, found {totals[gene]}."
            )

    return counts, totals


def print_results(counts, totals):
    print("\nVCV outcome distribution")

    for gene in GENES:
        print(f"\n{gene} (n={totals[gene]})")

        for outcome in OUTCOMES:
            count = counts[(gene, outcome)]
            percentage = count / totals[gene] * 100

            print(
                f"{outcome}: {count} "
                f"({percentage:.2f}%)"
            )


def make_figure(counts, totals):
    positions = range(len(OUTCOMES))
    width = 0.36

    fig, ax = plt.subplots(figsize=(9, 5.5))

    for gene, offset in zip(GENES, [-width / 2, width / 2]):
        percentages = [
            counts[(gene, outcome)] / totals[gene] * 100
            for outcome in OUTCOMES
        ]

        bars = ax.bar(
            [position + offset for position in positions],
            percentages,
            width,
            label=f"{gene} (n={totals[gene]})"
        )

        for bar, outcome in zip(bars, OUTCOMES):
            count = counts[(gene, outcome)]
            percentage = count / totals[gene] * 100

            ax.annotate(
                f"{count}\n({percentage:.2f}%)",
                xy=(
                    bar.get_x() + bar.get_width() / 2,
                    bar.get_height()
                ),
                xytext=(0, 5),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=9
            )

    ax.set_title(
        "VCV-level outcome distribution in BRCA1 and BRCA2",
        fontsize=13
    )

    ax.set_xlabel("VCV outcome")
    ax.set_ylabel("Sampled VCVs (%)")

    ax.set_xticks(list(positions))
    ax.set_xticklabels(LABELS)

    ax.set_ylim(0, 100)
    ax.set_yticks(range(0, 101, 10))

    ax.legend(title="Gene", frameon=False)

    ax.grid(axis="y", linestyle="--", alpha=0.3)
    ax.set_axisbelow(True)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.text(
        0.5,
        0.015,
        "Percentages are calculated using 400 sampled VCVs per gene.",
        ha="center",
        fontsize=9
    )

    fig.tight_layout(rect=[0, 0.05, 1, 1])

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    fig.savefig(
        OUTPUT_DIR / "figure1_vcv_outcomes.png",
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        OUTPUT_DIR / "figure1_vcv_outcomes.pdf",
        bbox_inches="tight"
    )

    plt.close(fig)

    print("\nFigure saved successfully.")
    print("PNG: figures/figure1_vcv_outcomes.png")
    print("PDF: figures/figure1_vcv_outcomes.pdf")


def main():
    rows = load_data()
    counts, totals = analyse_outcomes(rows)

    print_results(counts, totals)
    make_figure(counts, totals)


if __name__ == "__main__":
    main()