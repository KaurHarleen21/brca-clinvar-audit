import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

from statsmodels.genmod.cov_struct import Exchangeable
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]

DATA_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "brca_rcv_review_association.csv"
)

OUTPUT_DIR = PROJECT_DIR / "data" / "processed"

RESULTS_FILE = OUTPUT_DIR / "brca_review_status_gee_results.csv"

REPORT_FILE = OUTPUT_DIR / "brca_review_status_gee_report.txt"


def load_data():

    df = pd.read_csv(DATA_FILE)

    # Keep only records with assessable classifications.

    df = df[
        df["disagreement_status"].isin([
            "discordant",
            "concordant"
        ])
    ].copy()

    # Binary outcome: 1 = discordant, 0 = concordant.

    df["discordant"] = (
        df["disagreement_status"] == "discordant"
    ).astype(int)

    # Each variant forms its own cluster.

    df["vcv_cluster"] = (
        df["gene"].astype(str)
        + "_"
        + df["vcv"].astype(str)
    )

    # Express the predictor per 10 percentage-point increase.

    df["criteria_fraction_10pct"] = (
        df["criteria_reviewed_fraction"] * 10
    )

    # Log-transform submission count for adjustment.

    df["log_scv_count"] = np.log(
        df["classified_scv_count"]
    )

    return df


def fit_model(name, formula, data):

    print(f"\n========== {name} ==========")

    model = smf.gee(
        formula=formula,
        groups="vcv_cluster",
        data=data,
        family=sm.families.Binomial(),
        cov_struct=Exchangeable()
    )

    result = model.fit(
        maxiter=100,
        cov_type="robust"
    )

    print(result.summary())

    return result


def collect_results(name, result, nobs, clusters):

    rows = []

    confidence = result.conf_int()

    for term in result.params.index:

        coefficient = float(result.params[term])

        standard_error = float(result.bse[term])

        lower = float(confidence.loc[term, 0])

        upper = float(confidence.loc[term, 1])

        rows.append({

            "model": name,

            "term": term,

            "coefficient": coefficient,

            "robust_standard_error": standard_error,

            "odds_ratio": np.exp(coefficient),

            "ci_lower": np.exp(lower),

            "ci_upper": np.exp(upper),

            "p_value": float(result.pvalues[term]),

            "observations": nobs,

            "vcv_clusters": clusters

        })

    return rows


def main():

    print("Loading review-status dataset...")

    df = load_data()

    print("\n========== DATASET SUMMARY ==========")

    print("Observations:", len(df))

    print("Unique VCV clusters:", df["vcv_cluster"].nunique())

    print("\nOutcome distribution:")

    print(df["discordant"].value_counts())

    # Primary opportunity-adjusted model.

    model_b = fit_model(
        "MODEL B: OPPORTUNITY-ADJUSTED GEE",
        "discordant ~ criteria_fraction_10pct "
        "+ C(gene) + log_scv_count",
        df
    )

    # Comparison model without submission-count adjustment.

    model_a = fit_model(
        "MODEL A: GENE-ADJUSTED GEE",
        "discordant ~ criteria_fraction_10pct + C(gene)",
        df
    )

    results = []

    results.extend(
        collect_results(
            "Model B",
            model_b,
            len(df),
            df["vcv_cluster"].nunique()
        )
    )

    results.extend(
        collect_results(
            "Model A",
            model_a,
            len(df),
            df["vcv_cluster"].nunique()
        )
    )

    pd.DataFrame(results).to_csv(
        RESULTS_FILE,
        index=False
    )

    with REPORT_FILE.open("w", encoding="utf-8") as file:

        file.write(
            "BRCA1 AND BRCA2 REVIEW-STATUS GEE ANALYSIS\n\n"
        )

        file.write("MODEL B: OPPORTUNITY-ADJUSTED GEE\n\n")

        file.write(str(model_b.summary()))

        file.write("\n\nMODEL A: GENE-ADJUSTED GEE\n\n")

        file.write(str(model_a.summary()))

    print("\n========== ANALYSIS COMPLETE ==========")

    print("Results saved:", RESULTS_FILE)

    print("Model report saved:", REPORT_FILE)


if __name__ == "__main__":
    main()