import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

from statsmodels.genmod.cov_struct import (
    Exchangeable,
    Independence
)

from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]

DATA_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "brca_rcv_review_association.csv"
)

OUTPUT_DIR = PROJECT_DIR / "data" / "processed"

RESULT_FILE = OUTPUT_DIR / "brca_gee_sensitivity.csv"

REPORT_FILE = OUTPUT_DIR / "brca_gee_sensitivity_report.txt"


def load_data():

    df = pd.read_csv(DATA_FILE)

    df = df[
        df["disagreement_status"].isin([
            "discordant",
            "concordant"
        ])
    ].copy()

    df["discordant"] = (
        df["disagreement_status"] == "discordant"
    ).astype(int)

    df["vcv_cluster"] = (
        df["gene"].astype(str)
        + "_"
        + df["vcv"].astype(str)
    )

    df["criteria_fraction_10pct"] = (
        df["criteria_reviewed_fraction"] * 10
    )

    df["log_scv_count"] = np.log(
        df["classified_scv_count"]
    )

    df["all_criteria_reviewed"] = (
        np.isclose(
            df["criteria_reviewed_fraction"],
            1.0
        )
    ).astype(int)

    return df


def analyse_model(name, formula, correlation, data):

    model = smf.gee(
        formula=formula,
        groups="vcv_cluster",
        data=data,
        family=sm.families.Binomial(),
        cov_struct=correlation
    )

    result = model.fit(
        maxiter=100,
        cov_type="robust"
    )

    print(f"\n========== {name} ==========")

    print(result.summary())

    rows = []

    confidence = result.conf_int()

    for term in result.params.index:

        beta = float(result.params[term])

        lower = float(confidence.loc[term, 0])

        upper = float(confidence.loc[term, 1])

        rows.append({

            "model": name,

            "term": term,

            "odds_ratio": np.exp(beta),

            "ci_lower": np.exp(lower),

            "ci_upper": np.exp(upper),

            "p_value": float(result.pvalues[term]),

            "observations": len(data),

            "vcv_clusters": data["vcv_cluster"].nunique()

        })

    return result, rows


def main():

    print("Loading dataset...")

    df = load_data()

    print("Observations:", len(df))

    print(
        "VCV clusters:",
        df["vcv_cluster"].nunique()
    )

    models = [

        (
            "Continuous_Exchangeable",

            "discordant ~ criteria_fraction_10pct "
            "+ C(gene) + log_scv_count",

            Exchangeable()

        ),

        (
            "Continuous_Independence",

            "discordant ~ criteria_fraction_10pct "
            "+ C(gene) + log_scv_count",

            Independence()

        ),

        (
            "Binary_Exchangeable",

            "discordant ~ all_criteria_reviewed "
            "+ C(gene) + log_scv_count",

            Exchangeable()

        )

    ]

    all_results = []

    reports = []

    for name, formula, correlation in models:

        result, rows = analyse_model(
            name,
            formula,
            correlation,
            df
        )

        all_results.extend(rows)

        reports.append(
            f"\n{name}\n\n{result.summary()}\n"
        )

    pd.DataFrame(all_results).to_csv(
        RESULT_FILE,
        index=False
    )

    with REPORT_FILE.open(
        "w",
        encoding="utf-8"
    ) as file:

        file.write(
            "BRCA GEE SENSITIVITY ANALYSIS\n"
        )

        file.writelines(reports)

    print("\n========== SENSITIVITY ANALYSIS COMPLETE ==========")

    print("Results saved:", RESULT_FILE)

    print("Report saved:", REPORT_FILE)


if __name__ == "__main__":
    main()