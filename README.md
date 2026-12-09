# BRCA ClinVar Audit

**A computational audit of submitter-level germline classification disagreement in BRCA1 and BRCA2 ClinVar records.**

## Overview

This project investigates disagreement between individual submitters reporting germline variant classifications for BRCA1 and BRCA2 in NCBI ClinVar.

The study uses a defined sample of variant-level records, archived variant–condition XML records, individual submitter assertions, rule-based classification harmonisation and statistical analyses.

The computational workflow combines bioinformatics data retrieval, XML parsing, assertion-level data extraction, independent validation, statistical testing and visualisation using Python.

The investigation is observational and exploratory. It examines agreement between ClinVar submitters; it does not establish the biological truth of a variant classification, predict pathogenicity or provide clinical guidance.

- **Project:** BRCA ClinVar Audit
- **Author:** Harleen Kaur
- **Data source:** NCBI ClinVar
- **Repository:** [KaurHarleen21/brca-clinvar-audit](https://github.com/KaurHarleen21/brca-clinvar-audit)
- **Approach:** Computational biology and statistical genomics


---

## 1. Research question

How do submitter-reported germline classification disagreement patterns differ between sampled BRCA1 and BRCA2 ClinVar variants, and how are disagreement outcomes associated with submission-level review-status characteristics and the number of classified submissions?

The analysis addresses three related questions:

1. How frequently can a sampled variant be assessed using its linked variant–condition records?
2. Among assessable variants, how frequently does at least one linked condition-specific record contain discordant classifications?
3. Among assessable condition-specific records, how are disagreement outcomes associated with review-status characteristics and classified submission counts?

These questions use different record levels and statistical denominators. They should not be interpreted as interchangeable measures.

---

## 2. Study overview

The expanded study contains the following records:

| Unit | BRCA1 | BRCA2 | Total |
|---|---:|---:|---:|
| Sampled VCV records | 400 | 400 | 800 |
| Linked RCV records | 874 | 962 | 1,836 |
| Germline SCV submissions | 1,193 | 1,405 | 2,598 |
| Complete SCV assertion inventory | 1,310 | 1,413 | 2,723 |

The complete assertion inventory contains 2,723 individual SCV assertions.

Of these:

- 2,598 contain a germline classification element.
- 117 have no recognised classification element.
- 6 are somatic clinical-impact assertions.
- 2 are oncogenicity assertions.

The 125 assertions without a germline classification element must be distinguished from the 95 RCV records with no germline SCVs. These are counts at different levels of the ClinVar record hierarchy.

The main germline classification analysis uses the 2,598 germline submissions.

---

## 3. ClinVar record hierarchy

Three ClinVar record levels are maintained throughout the analysis.

### VCV — Variant-level record

A VCV represents a variant-level aggregate.

VCVs are the sampling units and are used for variant-level summaries.

### RCV — Variant–condition record

An RCV represents a variant associated with a particular condition.

Classification disagreement is assessed within an RCV. Submissions associated with different conditions are not compared directly.

### SCV — Individual submitter assertion

An SCV represents an individual submitter assertion.

Individual classification labels, review statuses and available evaluation dates are extracted from these records.

The hierarchy is:

**VCV → RCV → SCV**

A VCV can link to multiple RCVs, and an RCV can contain multiple SCV assertions.

Maintaining these record-level distinctions is essential for defining appropriate sampling units, outcomes and statistical denominators.

---

## 4. Sampling and data provenance

### Gene selection

The investigation focuses on BRCA1 and BRCA2, genes relevant to hereditary breast and ovarian cancer susceptibility.

The study uses the following NCBI ClinVar single-gene query frames:

- `BRCA1[gene] AND single_gene[prop]`
- `BRCA2[gene] AND single_gene[prop]`

The historical search-frame sizes recorded in the archived source files were:

| Gene | Historical search-frame size | Selected VCVs |
|---|---:|---:|
| BRCA1 | 14,136 | 400 |
| BRCA2 | 22,062 | 400 |
| **Total** | **36,198** | **800** |

### Sampling procedure

For each gene:

1. Retrieve matching ClinVar UIDs using NCBI E-utilities.
2. Retrieve the historical UID frame using pagination.
3. Sort the retrieved UIDs numerically.
4. Select 400 UIDs without replacement using Python's `random.Random(42).sample`.
5. Retain the selected UID order and associated ESummary records.

The random seed was 42 for both genes.

The selected UID lists and ESummary records were subsequently used to construct an 800-row sampling manifest.

The manifest was checked against the archived JSON source files for selected UIDs, VCV accessions, versioned accessions and variant titles.

### Archived source snapshot

The raw ClinVar files are not tracked in the Git repository. They are retained in a separate source archive:

`brca_clinvar_source_snapshot_20261208.zip`

The two JSON files contain the selected VCV UIDs, sampling metadata and ESummary records. The 1,836 XML files contain the linked RCV records used for SCV extraction and offline validation.

SHA-256:

`7eb5a1108720696b4f03a605fa9ccab1699bbd877b9f8ee25334580f87ca56b1`

The archive is intended to accompany the expanded-study GitHub release.

### Sampling limitation

The complete ordered historical UID lists for the original search frames were not archived.

Consequently, the selected historical samples are identifiable through the saved source files, but the original sampling process cannot necessarily be recreated from seed 42 alone against a later ClinVar database snapshot.

The `search_results` object in the archived JSON is project metadata, not a verbatim ESearch API response.

Historical XML files from the earlier BRCA1 pilot are retained separately and are not part of the 1,836-record expanded-study snapshot.

---

## 5. Analysis workflow

The project follows a staged computational workflow.

### Stage 1 — Data retrieval and sampling

Retrieve ClinVar search records and construct the per-gene random samples.

### Stage 2 — VCV–RCV relationship resolution

Identify the RCV records linked to the selected VCVs and preserve variant-to-condition relationships.

### Stage 3 — RCV XML collection

Retrieve and cache XML records associated with the sampled relationships.

The expanded study contains 1,836 cached RCV XML records.

### Stage 4 — SCV assertion extraction

Parse the XML records and extract individual submitter assertions, including classification, review-status and available evaluation-date information.

Construct:

- A complete SCV assertion inventory.
- A germline-only submission dataset for the main classification analysis.

### Stage 5 — Independent validation

Reparse the archived XML and compare source assertions against the generated assertion inventory and germline submission dataset.

### Stage 6 — Classification harmonisation

Preserve original ClinVar labels while assigning recognised classifications to project-defined analytical groups.

### Stage 7 — Disagreement assessment

Evaluate classification agreement within each RCV.

### Stage 8 — VCV aggregation

Aggregate RCV-level outcomes to the sampled VCV level.

### Stage 9 — Statistical analysis

Perform primary gene comparisons, exploratory opportunity analyses, clustered GEE modelling and sensitivity analyses.

### Stage 10 — Visualisation and reporting

Generate scientific figures, processed datasets and research documentation.

---

## 6. Classification harmonisation

Original classification labels are retained in the processed datasets.

For the disagreement analysis, recognised germline classification labels are mapped to three project-defined analytical groups.

| Analysis group | Included classifications |
|---|---|
| `pathogenic_risk` | Pathogenic; Likely pathogenic; Pathogenic, low penetrance; Likely pathogenic, low penetrance; established risk allele; likely risk allele |
| `uncertain` | Uncertain significance; uncertain risk allele; VUS-high; VUS-mid; VUS-low |
| `benign` | Benign; Likely benign |

Empty values, `not provided` and `no classification provided` are treated as unclassified.

Non-empty labels outside the mapping are counted as unmapped.

### Submission distribution

Among the 2,598 germline submissions:

| Analysis group | Submissions |
|---|---:|
| Pathogenic/risk | 864 |
| Uncertain | 826 |
| Benign | 887 |
| Unclassified | 21 |
| Unmapped | 0 |
| **Total** | **2,598** |

The `pathogenic_risk` group combines pathogenicity and risk-allele terminology.

This is an analytical simplification for the disagreement audit. It is not a reproduction of ClinVar's complete classification framework or a replacement for the original classification labels.

### RCV outcome definitions

Each RCV receives one of four outcomes.

**Concordant**

All extracted germline submissions have recognised classifications, and all map to the same analytical group.

**Partially concordant**

The recognised classified submissions agree, but at least one other submission is unclassified or unmapped.

**Discordant**

At least two recognised classified submissions map to different analytical groups.

**Not assessable**

Fewer than two recognised classified submissions are available for comparison.

Not-assessable records are not treated as concordant.

A discordant RCV can contain additional unclassified submissions because disagreement is determined using the recognised classified submissions.

---

## 7. Results

### 7.1 RCV-level disagreement outcomes

| RCV outcome | BRCA1 | BRCA2 | Total |
|---|---:|---:|---:|
| Concordant | 174 | 188 | 362 |
| Partially concordant | 2 | 0 | 2 |
| Discordant | 61 | 84 | 145 |
| Not assessable | 637 | 690 | 1,327 |
| **Total** | **874** | **962** | **1,836** |

The not-assessable category is important when interpreting these findings.

An RCV with insufficient classified submissions does not provide evidence that submitters agree.

### 7.2 VCV-level assessability

A VCV is defined as assessable when at least one linked RCV is classified as concordant, partially concordant or discordant.

A VCV has observed disagreement when at least one linked RCV is discordant.

| Measure | BRCA1 | BRCA2 |
|---|---:|---:|
| Sampled VCVs | 400 | 400 |
| Assessable VCVs | 125 | 157 |
| VCVs with at least one discordant RCV | 46 | 73 |
| Assessability | 31.25% | 39.25% |
| Discordance among assessable VCVs | 36.80% | 46.50% |

### 7.3 Primary statistical comparisons

The primary comparisons use Fisher's exact tests and confidence intervals for differences in proportions.

Holm correction was applied to the two primary Fisher-test comparisons.

| Comparison (BRCA2 − BRCA1) | Difference | 95% CI | Odds ratio | Fisher p-value | Holm-adjusted p-value |
|---|---:|---:|---:|---:|---:|
| VCV assessability | +8.00 pp | +1.38 to +14.52 | 1.4214 | 0.021702 | 0.043405 |
| Discordance among assessable VCVs | +9.70 pp | −1.89 to +20.82 | 1.4925 | 0.115147 | 0.115147 |

The assessability comparison remained statistically significant after Holm adjustment.

BRCA2 had higher VCV assessability than BRCA1 in this sample.

However, the difference in the proportion of assessable VCVs containing at least one discordant RCV did not reach the conventional 0.05 significance threshold after adjustment.

These findings must be interpreted separately. Higher assessability does not establish higher biological pathogenicity or clinical risk.

### 7.4 Exploratory VCV opportunity analysis

The opportunity analysis examines the distribution of assessable RCVs and disagreement fractions within individual VCVs.

Among assessable VCVs:

| Measure | BRCA1 | BRCA2 |
|---|---:|---:|
| Mean assessable RCVs per VCV | 1.896 | 1.732 |
| Mean within-VCV discordance fraction | 27.43% | 40.55% |
| Median within-VCV discordance fraction | 0% | 0% |

Two exploratory Mann–Whitney tests were corrected together using the Holm step-down procedure.

| Exploratory comparison | Raw p-value | Holm-adjusted p-value |
|---|---:|---:|
| Assessable RCVs per VCV | 0.185602 | 0.185602 |
| Within-VCV discordance fraction | 0.024052 | 0.048104 |

The BRCA2-minus-BRCA1 difference in the mean within-VCV discordance fraction was:

**+13.13 percentage points**

The 10,000-resample percentile bootstrap 95% confidence interval was:

**+3.20 to +23.11 percentage points**

The Mann–Whitney test evaluates distributional or rank differences. The bootstrap interval estimates the difference between group means.

These are different inferential quantities.

This analysis is exploratory. Both group medians were zero, and its Holm correction applies only to the two opportunity-analysis tests.

---

## 8. Statistical modelling

### 8.1 Review-status association: Generalised Estimating Equations

A binomial GEE with a logit link was used to investigate associations between RCV disagreement outcomes and submission-level characteristics.

The primary model included:

- BRCA gene.
- criteria-provided-or-higher review-status fraction.
- Log classified SCV submission count.

The model used:

- 507 RCV observations.
- 282 gene–VCV clusters.
- An exchangeable working correlation structure.
- Robust covariance estimates.

Only fully concordant and discordant RCVs were retained.

The model excluded:

- 1,327 not-assessable RCVs.
- 2 partially concordant RCVs.

The resulting observations comprised 235 BRCA1 RCVs and 272 BRCA2 RCVs.

| Predictor | Odds ratio | 95% CI | p-value |
|---|---:|---:|---:|
| BRCA2 vs BRCA1 | 1.532 | 0.977–2.401 | 0.063 |
| criteria-provided-or-higher review-status fraction, per 10 percentage-point increase | 1.080 | 0.986–1.183 | 0.099 |
| Log classified SCV count | 2.296 | 1.444–3.651 | 0.000443 |

The BRCA2 gene term and continuous criteria-reviewed-fraction term did not reach the conventional 0.05 significance threshold in the primary model.

The classified-submission-count term showed a positive adjusted association with disagreement.

This association should not be interpreted as causal. A larger number of classified submissions may provide more opportunities to observe disagreement.

### 8.2 Definition and interpretation of the review-status predictor

The **criteria-provided-or-higher review-status fraction** (stored in the column `criteria_reviewed_fraction`) is calculated for each RCV as follows: the numerator is the number of germline SCVs whose classification maps to one of the recognised project analysis groups (`pathogenic_risk`, `uncertain`, or `benign`) and whose individual SCV `ReviewStatus` is one of `criteria provided, single submitter`, `reviewed by expert panel`, or `practice guideline`. The denominator is the total number of germline SCVs whose classification maps to one of those recognised groups. The three included review statuses correspond to ClinVar's one-star, three-star, and four-star SCV review-status levels. Expert-panel and practice-guideline submissions have additional requirements beyond the single-submitter criteria-provided level. In this snapshot, the numerator is 2,259: 2,088 single-submitter criteria-provided SCVs, 171 expert-panel SCVs, and zero practice-guideline SCVs. The denominator is 2,577 recognised classified SCVs. The 317 classified SCVs with `no assertion criteria provided` and one flagged submission remain in the denominator but not the numerator. The 21 `no classification provided` submissions are excluded from the classified denominator. The fraction is blank when the denominator is zero. This is an operational review-status measure, not a direct measure of evidence quality, evidence strength, or biological certainty.

The predictor is scaled by multiplying this fraction by 10, so the reported odds ratio corresponds to a 10-percentage-point increase. The measure describes submission review-status categories and must not be interpreted as an independent assessment of the underlying evidence.

### 8.3 Sensitivity analysis

A binary sensitivity specification produced a borderline p-value of 0.047.

This result is treated as exploratory, not confirmatory evidence.

It is not presented selectively as proof of a statistically significant gene effect.

Sensitivity outputs are retained in the processed data and research report.

---

## 9. Figures

The repository contains PNG and PDF versions of four scientific figures.

| Figure | File | Description |
|---|---|---|
| 1 | `figure1_vcv_outcomes.png` | RCV outcome distribution across sampled BRCA1 and BRCA2 VCVs |
| 2 | `figure2_vcv_opportunities.png` | VCV-level assessability and disagreement opportunities |
| 3 | `figure3_review_fraction.png` | criteria-provided-or-higher review-status fraction by RCV outcome in the GEE analysis set |
| 4 | `figure4_gee_forest.png` | Odds ratios and confidence intervals from the primary GEE model |

All four figure pairs are stored under `figures/`.

---

## 10. Data products

The principal processed datasets are stored under `data/processed/`.

| File | Description |
|---|---|
| `brca_sampling_manifest.csv` | Selected VCV sampling manifest; 800 rows |
| `brca_vcv_rcv_links.csv` | Sampled VCV-to-RCV relationships; 1,836 rows |
| `brca_rcv_collection_log.csv` | RCV retrieval and collection information |
| `brca_scv_submissions.csv` | Germline SCV submissions; 2,598 rows |
| `brca_scv_assertion_inventory.csv` | Complete SCV assertion inventory; 2,723 rows |
| `brca_rcv_disagreement_audit.csv` | RCV classification harmonisation and outcomes |
| `brca_vcv_outcome_summary.csv` | VCV-level outcome summaries |
| `brca_statistical_comparison.csv` | Primary VCV-level comparisons |
| `brca_vcv_opportunity_summary.csv` | Exploratory VCV opportunity summaries |
| `brca_vcv_opportunity_comparison.csv` | Exploratory opportunity comparisons |
| `brca_review_status_gee_results.csv` | Primary GEE estimates |
| `brca_gee_sensitivity.csv` | GEE sensitivity results |

Additional processed files provide review-status summaries, RCV profiles, collection logs and audit information.

Detailed field definitions are documented in:

- `docs/data_dictionary.md`
- `docs/methodology.md`

The expanded findings and interpretation are documented in:

- `reports/final_research_report.md`

---

## 11. Validation and testing

Validation was treated as a separate part of the workflow. Successful extraction alone was not assumed to establish data correctness.

### Assertion inventory validation

An independent validation utility reparsed the 1,836 cached RCV XML files and compared the extracted assertions with the generated assertion inventory.

The recorded validation result was:

- 16 validation checks passed.
- Zero missing assertions.
- Zero extra assertions.
- Zero assertion-field mismatches.
- Zero mismatches in the 2,598-row germline subset.

The validation report is stored at:

`reports/assertion_inventory_validation.txt`

The XML extraction validation report is stored at:

`reports/xml_extraction_validation.txt`

These checks establish consistency between the archived XML snapshot and the derived tables. They are not a fresh independent retrieval from NCBI.

### Automated tests

The latest recorded full automated test run passed:

**31/31 tests.**

Run the test suite using:

```powershell
python -m unittest discover -s tests -v
```

Check Python syntax using:

```powershell
python -m compileall -q scripts tests
```

Run the assertion inventory validation utility using:

```powershell
python scripts/validate_assertion_inventory.py
```

A passing test suite validates the implemented checks covered by those tests. It does not independently establish the validity of every scientific assumption or analytical decision.

---

## 12. Environment and reproducibility

The project uses Python. Pinned package versions are maintained in `requirements.txt`.

On Windows, a development environment can be configured using:

```powershell
python -m venv .venv

.\.venv\Scripts\Activate.ps1

python -m pip install --upgrade pip

python -m pip install -r requirements.txt
```

### Reproducibility status

The archived source snapshot, sampling manifest, processed datasets, analysis scripts, dependency specifications, validation utility and automated tests support inspection and verification of the reported analysis.

However, complete end-to-end reproduction from a separately created clean clone and environment has not yet been demonstrated.

Several scripts use established output paths. They should therefore be tested in a disposable clone or copy before attempting full regeneration.

Live ClinVar retrieval may return different records because ClinVar is continuously updated.

The historical collection scripts and the archived data snapshot should not be assumed to produce identical results when run against a later database state.

The existing processed tables and figures are retained so that the reported results can be inspected without repeating live collection.

---

## 13. Repository structure

The repository contains the following files and directories:

- `data/processed/`: processed datasets used in the analysis.
- `docs/`: methodology, data dictionary and references.
- `figures/`: generated figures in PNG and PDF formats.
- `reports/`: research report and validation records.
- `scripts/`: data collection, analysis, plotting and validation scripts.
- `tests/`: automated tests.
- `BRCA1_pilot_findings.md`: historical BRCA1 pilot.
- `CITATION.cff`: software citation metadata.
- `LICENSE`: MIT license for project code.
- `README.md`: project overview and instructions.
- `requirements.txt`: Python dependencies.

Raw ClinVar source files are distributed separately in the source archive and are not tracked in Git.

The repository also retains `BRCA1_pilot_findings.md`, which documents an earlier BRCA1 pilot based on conflict-enriched candidate selection.
That pilot was not a random sample and is not part of the expanded study's prevalence estimates or inferential dataset.

---

## 14. Limitations

Several limitations must be considered when interpreting the findings.

### Sampling-frame preservation

The complete ordered historical sampling frames were not archived. Seed 42 alone does not guarantee recreation of the original samples against a later ClinVar database snapshot.

### Database scope

The study examines selected ClinVar single-gene query frames. It is not a population-based study of all human BRCA1 or BRCA2 variants.

### Classification harmonisation

The analytical mapping is project-defined. In particular, pathogenicity and risk-allele classifications are grouped together for this exploratory comparison.

### Assessability

A substantial proportion of RCV records could not be assessed under the requirement for at least two recognised classified submissions.

Not-assessable does not mean concordant.

### Missing dates

There are 111 germline submissions without a classification evaluation date.

These dates remain missing. Observation dates were not substituted for missing classification evaluation dates.

### Review status

Review status provides information about the review and criteria status recorded for an assertion.

It is not a direct quantitative measure of evidence quality or biological certainty.

### GEE analysis

The primary GEE is restricted to 507 fully concordant or discordant RCV observations.

Not-assessable and partially concordant observations are excluded from this model.

### Potential dependence

The review-status predictor and disagreement outcome are derived from the same underlying SCV submissions. This may introduce dependence and ascertainment concerns.

### Multiple testing

Holm adjustment was applied within two explicitly defined testing families:

1. The two primary Fisher exact comparisons.
2. The two exploratory opportunity-analysis comparisons.

These corrections were not applied across every statistical analysis in the project.

### Interpretation

This is an observational and exploratory computational biology study.

It does not establish causality, adjudicate the biological truth of a clinical assertion, predict pathogenicity or support individual clinical decisions.

---

## 15. References and citation

The principal data source is NCBI ClinVar.

Researchers reusing the data should cite ClinVar and consult its documentation describing the record hierarchy, submission model, classification terminology and review status.

The project bibliography and methodological references are maintained in:

`docs/references.md`

Citation metadata is provided in:

`CITATION.cff`

The archived ClinVar records represent a dated data snapshot. Current ClinVar records may differ from the versions used in this analysis.

---

## Project scope

This project was developed as an undergraduate computational biology investigation combining bioinformatics data processing, statistical analysis and research documentation.

Its central emphasis is on transparent data handling, explicit analytical definitions, independent validation and appropriately qualified scientific interpretation.

The objective is to make the computational process, supporting data products and limitations inspectable by other researchers.
