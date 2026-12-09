import csv
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
INPUT_FILE = ROOT / "data" / "processed" / "brca_rcv_review_association.csv"
OUTPUT_DIR = ROOT / "figures"

GROUPS = ["concordant", "discordant"]

EXPECTED_COUNTS = {
    "concordant": 362,
    "discordant": 145,
}


def load_data():
    with open(INPUT_FILE, newline="", encoding="utf-8-sig") as file:
        rows = list(csv.DictReader(file))

    grouped = {group: [] for group in GROUPS}
    seen = set()

    for row in rows:
        status = row["disagreement_status"]

        if status not in GROUPS:
            continue

        key = (row["gene"], row["rcv_accession"])

        if key in seen:
            raise ValueError(f"Duplicate RCV: {key}")

        seen.add(key)

        value = row["criteria_reviewed_fraction"]

        if value == "":
            raise ValueError(
                f"Missing criteria fraction: {row['rcv_accession']}"
            )

        value = float(value)

        if not 0 <= value <= 1:
            raise ValueError(f"Invalid fraction: {value}")

        grouped[status].append(value)

    for group in GROUPS:
        if len(grouped[group]) != EXPECTED_COUNTS[group]:
            raise ValueError(
                f"Unexpected count for {group}: {len(grouped[group])}"
            )

    return grouped


def print_summary(grouped):
    print("\nCriteria-provided-or-higher review-status fraction")

    for group, values in grouped.items():
        complete = sum(value == 1.0 for value in values)
        incomplete = len(values) - complete

        print(f"\n{group.title()}")
        print("Total RCVs:", len(values))
        print("100%:", complete)
        print("Below 100%:", incomplete)
        print(f"Mean: {sum(values) / len(values) * 100:.2f}%")


def create_figure(grouped):
    fig, axes = plt.subplots(1, 2, figsize=(10, 5))

    # Panel A: all included RCVs

    ax = axes[0]

    complete_percentages = []
    incomplete_percentages = []

    for group in GROUPS:
        values = grouped[group]

        complete = sum(value == 1.0 for value in values)
        incomplete = len(values) - complete

        total = len(values)

        complete_percentages.append(complete / total * 100)
        incomplete_percentages.append(incomplete / total * 100)

    positions = range(len(GROUPS))

    ax.bar(
        positions,
        complete_percentages,
        color="tab:blue",
        width=0.65
    )

    ax.bar(
        positions,
        incomplete_percentages,
        bottom=complete_percentages,
        color="tab:orange",
        width=0.65
    )

    for i, group in enumerate(GROUPS):
        values = grouped[group]

        complete = sum(value == 1.0 for value in values)
        incomplete = len(values) - complete
        total = len(values)

        ax.text(
            i,
            complete_percentages[i] / 2,
            f"{complete}\n({complete / total * 100:.1f}%)",
            ha="center",
            va="center",
            fontsize=9,
            color="white"
        )

        ax.text(
            i,
            complete_percentages[i]
            + incomplete_percentages[i] / 2,
            f"{incomplete}\n({incomplete / total * 100:.1f}%)",
            ha="center",
            va="center",
            fontsize=9,
            color="black"
        )

    ax.set_xticks(list(positions))
    ax.set_xticklabels(
        [
            f"Concordant\n(n={len(grouped['concordant'])})",
            f"Discordant\n(n={len(grouped['discordant'])})"
        ]
    )

    ax.set_ylim(0, 100)
    ax.set_ylabel("RCV records (%)")
    ax.set_title("All included RCVs")

    ax.set_yticks(range(0, 101, 20))

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel B: RCVs with a fraction below 100%

    ax = axes[1]

    for group in GROUPS:
        values = sorted(
            value * 100
            for value in grouped[group]
            if value < 1.0
        )

        counts = Counter(values)
        x_values = sorted(counts)

        cumulative = 0
        y_values = []

        for value in x_values:
            cumulative += counts[value]
            y_values.append(
                cumulative / len(values) * 100
            )

        ax.step(
            [x_values[0] - 1] + x_values,
            [0] + y_values,
            where="post",
            linewidth=1.8,
            label=f"{group.title()} (n={len(values)})"
        )

    ax.set_xlim(0, 90)
    ax.set_ylim(0, 100)

    ax.set_xlabel("Criteria-provided-or-higher\nreview-status fraction (%)")
    ax.set_ylabel("Cumulative proportion (%)")

    ax.set_title("RCVs below 100%")

    ax.legend(frameon=False, fontsize=9)

    ax.grid(
        linestyle="--",
        alpha=0.3
    )

    ax.set_axisbelow(True)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.suptitle(
        "Criteria-provided-or-higher review-status fraction by RCV disagreement status",
        fontsize=12
    )

    fig.text(
        0.5,
        0.015,
        "Blue: 100% criteria-provided-or-higher review-status fraction. Orange: below 100%. "
        "Panel B includes only RCVs below 100%.",
        ha="center",
        fontsize=8
    )

    fig.tight_layout(rect=[0, 0.06, 1, 0.92])

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    fig.savefig(
        OUTPUT_DIR / "figure3_review_fraction.png",
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        OUTPUT_DIR / "figure3_review_fraction.pdf",
        bbox_inches="tight"
    )

    plt.close(fig)

    print("\nFigure 3 saved successfully.")


def main():
    grouped = load_data()
    print_summary(grouped)
    create_figure(grouped)


if __name__ == "__main__":
    main()