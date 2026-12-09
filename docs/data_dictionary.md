# Data dictionary

This document describes the expanded BRCA1/BRCA2 study tables under `data/processed/`. Unless otherwise noted, one CSV row is one record at the unit described below. Blank strings represent missing or structurally unavailable values; they are not automatically equivalent to zero.

## Identifier conventions

- **VCV**: ClinVar variant-level aggregate accession. `vcv` usually stores the accession used in the selected summary, including version where supplied.
- **RCV**: ClinVar variant–condition aggregate accession. `rcv_accession` is the base accession; `rcv_accession_version` includes the record version.
- **SCV**: ClinVar submitter assertion accession, usually including its version in `scv_accession`.
- **gene**: `BRCA1` or `BRCA2`.
- **variant** / **variant_title**: ClinVar display/title string captured in the archived record; not a canonical variant-normalisation replacement.

## `brca_sampling_manifest.csv`

**Unit:** one selected VCV; 800 rows (400 per gene). This file identifies the exact selected sample.

| Column | Meaning |
|---|---|
| `gene` | BRCA1 or BRCA2. |
| `sample_order` | Position of the selected UID in the archived per-gene selected UID list. |
| `clinvar_uid` | ClinVar numeric UID used for ESummary retrieval. |
| `vcv_accession` | VCV base accession. |
| `vcv_accession_version` | Versioned VCV accession. |
| `variant_title` | Variant title from the archived ESummary record. |
| `source` | Source label recorded in the sampling metadata. |
| `query` | Gene-specific ClinVar ESearch query. |
| `retrieved_at_utc` | Timestamp stored in the archived sampling JSON. |
| `sampling_frame_size` | Historical count of matching ClinVar records. |
| `sample_size_requested` | Requested sample size (400). |
| `sample_size_retrieved` | Number of selected records retrieved (400). |
| `random_seed` | Sampling seed (42). |
| `sampling_method` | Simple random sampling without replacement. |
| `sampling_frame_sorted_by` | Numeric ClinVar UID. |
| `sampling_frame_archive_status` | Explicit note that selected UIDs are retained but the complete ordered historical frame was not archived. |

## `brca_vcv_rcv_links.csv`

**Unit:** one unique VCV–RCV relationship; 1,836 rows.

| Column | Meaning |
|---|---|
| `gene` | Gene associated with the sampled variant. |
| `vcv` | Parent VCV accession. |
| `variant` | Variant title/description retained from the VCV summary. |
| `rcv_accession` | Linked RCV base accession. |

The audit found 1,836 rows, 1,836 unique RCV accessions, and no duplicate RCV-to-parent relationships.

## `brca_rcv_collection_log.csv`

**Unit:** one RCV retrieval/collection record; 1,836 rows.

| Column | Meaning |
|---|---|
| `gene` | BRCA1 or BRCA2. |
| `vcv` | Parent VCV accession. |
| `variant` | Variant title/description. |
| `rcv_accession` | RCV base accession. |
| `rcv_accession_version` | Versioned RCV accession. |
| `aggregate_classification` | Aggregate germline classification extracted from the RCV. Blank when unavailable in the RCV germline aggregate. |
| `aggregate_review_status` | Aggregate germline review status. Blank when unavailable. |
| `scv_assertions_total` | Total SCV assertions found in the RCV XML. |
| `germline_scv_count` | Number of SCV assertions containing a germline classification element. |
| `scv_without_germline_classification_count` | Number of SCV assertions without a germline classification element. |
| `retrieval_status` | `retrieved` or `retrieved_no_germline_scv` in this snapshot. |
| `retrieved_at_utc` | Collection timestamp. |
| `error` | Retrieval error text; blank for successful retrievals. |

Count identity checked for every row: `scv_assertions_total = germline_scv_count + scv_without_germline_classification_count`. The column name intentionally avoids calling assertions without a germline classification “non-germline”, because the absence of that XML element does not prove biological origin.

There are 95 RCVs with zero germline SCVs. Their aggregate classification and review status are blank by design.

## `brca_scv_submissions.csv`

**Unit:** one individual germline SCV submission; 2,598 rows.

| Column | Meaning |
|---|---|
| `gene` | BRCA1 or BRCA2. |
| `vcv` | Parent VCV accession. |
| `variant` | Variant title/description. |
| `rcv_accession` | RCV base accession. |
| `rcv_accession_version` | Versioned RCV accession. |
| `scv_accession` | Individual SCV accession and version. |
| `submitter_id` | ClinVar submitter organisation ID from the SCV XML. |
| `submitter_category` | Submitter organisation category from the SCV XML. |
| `submitter_type` | Submitter organisation type from the SCV XML. |
| `classification` | Original germline classification string; retained without replacing it by the harmonised group. |
| `review_status` | Individual SCV review status. |
| `evaluation_date` | `DateLastEvaluated` from the SCV Classification element. Blank when absent in source XML (111 rows). |
| `aggregate_classification` | Corresponding RCV aggregate germline classification. |
| `aggregate_review_status` | Corresponding RCV aggregate germline review status. |

This file contains germline-classified assertions only. The complete assertion inventory is broader.

## `brca_scv_assertion_inventory.csv`

**Unit:** one SCV assertion of any extracted classification type; 2,723 rows.

| Column | Meaning |
|---|---|
| `gene` | BRCA1 or BRCA2. |
| `vcv` | Parent VCV accession. |
| `variant` | Variant title/description. |
| `rcv_accession` | RCV base accession. |
| `rcv_accession_version` | Versioned RCV accession. |
| `scv_accession` | Individual SCV accession and version. |
| `submitter_id` | Submitter organisation ID. |
| `submitter_category` | Submitter organisation category. |
| `submitter_type` | Submitter organisation type. |
| `classification_type` | `germline`, `oncogenicity`, `somatic_clinical_impact`, or `none`. |
| `classification` | Extracted classification value for the selected classification type; blank when no recognised classification element is present. |
| `classification_status` | `classification_present` or `no_germline_classification` in this snapshot. |
| `review_status` | Individual SCV review status under the SCV Classification element. |
| `evaluation_date` | SCV `DateLastEvaluated`; blank when absent or when no applicable Classification node exists. |
| `aggregate_classification` | RCV aggregate germline classification; blank where unavailable. |
| `aggregate_review_status` | RCV aggregate germline review status; blank where unavailable. |

Observed `classification_type` counts: 2,598 germline; 117 none; 2 oncogenicity; 6 somatic clinical impact. The 125 rows without a germline classification are not all “unclassified” in the sense used for the germline disagreement analysis.

## `brca_rcv_disagreement_audit.csv`

**Unit:** one RCV-level disagreement audit; 1,836 rows.

| Column | Meaning |
|---|---|
| `gene`, `vcv`, `variant` | Gene and parent VCV metadata. |
| `rcv_accession`, `rcv_accession_version` | RCV identifier and version. |
| `aggregate_classification`, `aggregate_review_status` | RCV aggregate germline classification and review status. |
| `retrieval_status` | Collection state inherited from the collection log. |
| `scv_submission_count` | Germline SCV submissions associated with the RCV. |
| `classified_scv_count` | Submissions assigned to one of the recognised analytical classification groups. |
| `unclassified_scv_count` | Submissions with an empty or explicitly unprovided classification. |
| `unmapped_classification_count` | Non-empty classifications not covered by the mapping. |
| `pathogenic_risk_count` | Classified submissions mapped to `pathogenic_risk`. |
| `uncertain_count` | Classified submissions mapped to `uncertain`. |
| `benign_count` | Classified submissions mapped to `benign`. |
| `distinct_classification_groups` | Number of distinct mapped groups represented. |
| `classification_groups` | Recorded mapped group labels. |
| `original_classifications` | Original submission labels retained for traceability. |
| `criteria_provided_scv_count` | Count of germline SCV submissions with a qualifying individual review status: `criteria provided, single submitter`, `reviewed by expert panel`, or `practice guideline`. This field counts review-status categories; it is not itself restricted to recognised classified SCVs. |
| `no_assertion_criteria_scv_count` | SCVs whose review status indicates no assertion criteria were provided. |
| `review_status_profile` | Summary profile of individual review statuses; blank where no germline SCVs exist. |
| `submission_disagreement_status` | `not_assessable`, `discordant`, `concordant`, or `concordant_among_classified_submissions`. |

## `brca_vcv_outcome_summary.csv`

**Unit:** one sampled VCV; 800 rows.

| Column | Meaning |
|---|---|
| `gene`, `vcv`, `variant` | VCV identity and metadata. |
| `total_rcv_count` | Number of linked RCVs. |
| `assessable_rcv_count` | Linked RCVs with concordant, partially concordant or discordant status. |
| `concordant_rcv_count` | Fully concordant linked RCVs. |
| `partially_concordant_rcv_count` | Linked RCVs concordant among classified submissions. |
| `discordant_rcv_count` | Linked RCVs classified as discordant. |
| `not_assessable_rcv_count` | Linked RCVs with insufficient recognised classified submissions. |
| `has_assessable_rcv` | Boolean indicator that at least one assessable RCV exists. |
| `has_discordant_rcv` | Boolean indicator that at least one linked RCV is discordant. |
| `mixed_rcv_outcomes` | Summary indicator/description of differing outcomes among linked RCVs. |
| `vcv_outcome` | VCV-level outcome label assigned by the summarisation script. |

## Review-status tables

### `brca_rcv_review_association.csv`

**Unit:** one RCV; 1,836 rows.

- `gene`, `vcv`, `rcv_accession`: identifiers.
- `disagreement_status`: RCV outcome.
- `classified_scv_count`: recognised classified germline SCV denominator.
- `criteria_reviewed_scv_count`: Number of recognised classified germline SCVs whose individual review status is criteria-provided-or-higher.
- `no_assertion_criteria_scv_count`: SCVs whose review status says no assertion criteria were provided.
- `other_review_status_scv_count`: remaining review-status categories.
- `criteria_reviewed_fraction`: Ratio of `criteria_reviewed_scv_count` to `classified_scv_count`; blank when the denominator is zero.
- `review_status_category`: derived review-status category.
- `aggregate_review_status`: RCV aggregate review status.

The **criteria-provided-or-higher review-status fraction** (stored in the column `criteria_reviewed_fraction`) is calculated for each RCV as follows: the numerator is the number of germline SCVs whose classification maps to one of the recognised project analysis groups (`pathogenic_risk`, `uncertain`, or `benign`) and whose individual SCV `ReviewStatus` is one of `criteria provided, single submitter`, `reviewed by expert panel`, or `practice guideline`. The denominator is the total number of germline SCVs whose classification maps to one of those recognised groups. The three included review statuses correspond to ClinVar's one-star, three-star, and four-star SCV review-status levels. Expert-panel and practice-guideline submissions have additional requirements beyond the single-submitter criteria-provided level. In this snapshot, the numerator is 2,259: 2,088 single-submitter criteria-provided SCVs, 171 expert-panel SCVs, and zero practice-guideline SCVs. The denominator is 2,577 recognised classified SCVs. The 317 classified SCVs with `no assertion criteria provided` and one flagged submission remain in the denominator but not the numerator. The 21 `no classification provided` submissions are excluded from the classified denominator. The fraction is blank when the denominator is zero. This is an operational review-status measure, not a direct measure of evidence quality, evidence strength, or biological certainty.

### `brca_rcv_review_profiles.csv`

**Unit:** one RCV; 1,836 rows.

- `gene`, `rcv_accession`, `vcv`: identifiers.
- `disagreement_status`: RCV outcome.
- `germline_scv_count`: number of germline SCV submissions.
- `review_status_profile`: counts/profile of individual review-status categories; blank where there are no germline SCVs.

### `brca_review_status_summary.csv`

**Unit:** one gene × RCV outcome × individual review-status category combination; 25 rows.

- `gene`: BRCA1 or BRCA2.
- `disagreement_status`: RCV disagreement status.
- `individual_review_status`: SCV review-status category.
- `rcvs_in_outcome`: number of RCVs in that outcome stratum.
- `rcvs_with_germline_submissions`: number of RCVs with germline submissions.
- `rcvs_containing_this_status`: number of RCVs containing the status.
- `scv_submission_count`: total SCV submissions with that status in the stratum.

## Statistical output tables

### `brca_statistical_comparison.csv`

**Unit:** one primary gene-level comparison; 2 rows.

Contains the metric name, event and total counts by gene, proportions, confidence limits for each proportion, BRCA2-minus-BRCA1 difference and its confidence limits, BRCA2-versus-BRCA1 odds ratio, Fisher exact p-value and Holm-adjusted p-value.

### `brca_vcv_opportunity_summary.csv`

**Unit:** one gene; 2 rows.

Contains sampled and assessable VCV counts, mean/median assessable RCVs per VCV, total assessable and discordant RCVs, mean/median within-VCV discordance fraction, count of VCVs with discordance and the corresponding proportion.

### `brca_vcv_opportunity_comparison.csv`

**Unit:** one exploratory comparison; 2 rows.

- `comparison`: assessable RCVs per VCV or within-VCV discordance fraction.
- `test`: Mann–Whitney U.
- `p_value`: raw two-sided p-value.
- `holm_adjusted_p_value`: adjusted p-value within the two-test opportunity-analysis family.
- `multiple_testing_method`: Holm step-down.
- `multiple_testing_family`: identifies the opportunity-analysis test family.
- `bootstrap_ci_lower`, `bootstrap_ci_upper`: percentile bootstrap limits for the difference in mean within-VCV discordance fraction; blank for the RCV-opportunity comparison because no bootstrap interval was calculated for that metric.

### `brca_review_status_gee_results.csv`

**Unit:** one model term; 7 rows.

Contains model label, term, coefficient, robust standard error, odds ratio, confidence limits, p-value, observation count and VCV cluster count.

### `brca_gee_sensitivity.csv`

**Unit:** one model × term result; 12 rows.

Contains sensitivity model label, term, odds ratio, confidence limits, p-value, observations and VCV clusters. Interpret the binary criteria-reviewed specification as exploratory; its borderline result is not confirmatory.

## Report and figure files

- `data/processed/brca_gee_sensitivity_report.txt`: text summaries of sensitivity GEE models.
- `data/processed/brca_review_status_gee_report.txt`: primary and gene-adjusted GEE summaries.
- `reports/xml_extraction_validation.txt`: germline XML extraction validation record.
- `reports/assertion_inventory_validation.txt`: independent full assertion-inventory validation record.
- `figures/figure1_vcv_outcomes.*`: RCV outcome distributions.
- `figures/figure2_vcv_opportunities.*`: VCV-level opportunity summaries.
- `figures/figure3_review_fraction.*`: criteria-provided-or-higher review-status fraction visualisation.
- `figures/figure4_gee_forest.*`: primary GEE odds-ratio forest plot.

The repository also contains a small number of historical pilot outputs. Those are not part of the expanded study tables described above.
