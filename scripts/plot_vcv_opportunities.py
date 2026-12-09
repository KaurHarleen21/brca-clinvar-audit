import csv
from pathlib import Path

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = ROOT / "data" / "processed" / "brca_vcv_opportunity_summary.csv"
OUTPUT_DIR = ROOT / "figures"

GENES = ["BRCA1", "BRCA2"]


def load_data():
    with open(INPUT_FILE, newline="", encoding="utf-8-sig") as file:
        rows = list(csv.DictReader(file))

    data = {}

    for row in rows:
        gene = row["gene"]

        if gene in data:
            raise ValueError(f"Duplicate entry for {gene}")

        data[gene] = {
            "sampled": int(row["sampled_vcvs"]),
            "assessable": int(row["assessable_vcvs"]),
            "discordant": int(row["vcvs_with_discordance"]),
            "discordance_proportion": float(
                row["vcv_discordance_proportion"]
            ),
        }

    for gene in GENES:
        if gene not in data:
            raise ValueError(f"Missing data for {gene}")

        values = data[gene]

        if values["sampled"] <= 0:
            raise ValueError(f"Invalid sample size for {gene}")

        if not 0 <= values["discordant"] <= values["assessable"] <= values["sampled"]:
            raise ValueError(f"Invalid counts for {gene}")

        calculated = (
            values["discordant"] / values["assessable"]
            if values["assessable"] else 0
        )

        if abs(calculated - values["discordance_proportion"]) > 0.002:
            raise ValueError(f"Discordance proportion mismatch for {gene}")

    return data


def create_figure(data):
    genes = GENES

    assessability = [
        data[g]["assessable"] / data[g]["sampled"] * 100
        for g in genes
    ]

    discordance = [
        data[g]["discordant"] / data[g]["assessable"] * 100
        for g in genes
    ]

    fig, axes = plt.subplots(
        1, 2,
        figsize=(10, 4.8),
        sharey=True
    )

    panels = [
        (
            axes[0],
            assessability,
            "VCVs with at least one\nassessable RCV",
            "All sampled VCVs"
        ),
        (
            axes[1],
            discordance,
            "VCVs with at least one\ndiscordant RCV",
            "Assessable VCVs"
        ),
    ]

    for ax, percentages, title, denominator in panels:

        bars = ax.bar(genes, percentages, width=0.55)

        ax.set_title(title, fontsize=11, pad=12)
        ax.set_xlabel("Gene")
        ax.set_ylim(0, 55)
        ax.set_yticks(range(0, 56, 5))

        for bar, gene, percentage in zip(
            bars, genes, percentages
        ):
            values = data[gene]

            if denominator == "All sampled VCVs":
                numerator = values["assessable"]
                total = values["sampled"]
            else:
                numerator = values["discordant"]
                total = values["assessable"]

            ax.annotate(
                f"{numerator}/{total}\n({percentage:.2f}%)",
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

        ax.grid(axis="y", linestyle="--", alpha=0.3)
        ax.set_axisbelow(True)

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axes[0].set_ylabel("VCVs (%)")

    fig.suptitle(
        "Assessability and Discordance in BRCA1 and BRCA2",
        fontsize=13
    )

    fig.text(
        0.5,
        0.015,
        "Panel A uses all sampled VCVs as the denominator; "
        "Panel B uses VCVs with at least one assessable RCV.",
        ha="center",
        fontsize=8.5
    )

    fig.tight_layout(rect=[0, 0.07, 1, 0.93])

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    fig.savefig(
        OUTPUT_DIR / "figure2_vcv_opportunities.png",
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        OUTPUT_DIR / "figure2_vcv_opportunities.pdf",
        bbox_inches="tight"
    )

    plt.close(fig)

    print("\nFigure 2 generated successfully.")
    print("Saved PNG and PDF in the figures folder.")


def main():
    data = load_data()
    create_figure(data)


if __name__ == "__main__":
    main()