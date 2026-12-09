# Methodology

## 1. Study design and question

This is an exploratory, computational audit of submitter-reported germline classification disagreement in BRCA1 and BRCA2 ClinVar records.

The main question is:

> How do submitter-reported classification disagreement patterns differ between sampled BRCA1 and BRCA2 ClinVar variants, and how are disagreement outcomes associated with review-status characteristics and the number of classified submissions?

The analysis is observational. It evaluates agreement patterns among ClinVar submissions and does not determine which classification is biologically correct.

## 2. Data source and ClinVar record hierarchy

Data were retrieved from NCBI ClinVar using E-utilities and retained as a local source snapshot.

The analysis distinguishes three accessions:

- **VCV**: a variant-level aggregate record.
- **RCV**: an aggregate for a variant–condition relationship.
- **SCV**: an individual submitter's assertion.

VCVs define the sampling units. Each sampled VCV may be linked to one or more RCV records. Each RCV may contain individual SCV assertions. Disagreement is evaluated within an RCV; assertions attached to different conditions are not compared directly.

## 3. VCV sampling

Separate ClinVar single-gene searches were used:

- `BRCA1[gene] AND single_gene[prop]`
- `BRCA2[gene] AND single_gene[prop]`

The historical search-frame sizes recorded in the sampling JSON files were 14,136 for BRCA1 and 22,062 for BRCA2.

The sampling script retrieves the complete UID list using ESearch pagination. Each ESearch request uses `retmax=10000`; subsequent pages increment `retstart` by 10,000. The script checks that the reported count remains consistent across pages, that the number of IDs retrieved equals the reported count, and that duplicate UIDs are absent. The UID list is sorted numerically before sampling.

For each gene, `random.Random(42).sample(..., 400)` selects 400 UIDs without replacement. ESummary records are then retrieved for the selected IDs. The script checks that selected IDs are represented in the returned summaries.

The saved JSON includes the selected UID list in sampling order, the query, frame size, seed, retrieval timestamp and ESummary records. The separate sampling manifest contains one row per selected VCV and was checked against the archived JSON records: all 800 selected UIDs, VCV accessions, versioned accessions and titles matched.

### Sampling provenance limitation

The complete ordered historical UID lists used as sampling frames were not archived. Consequently, the selected sample can be identified from the saved files, but applying seed 42 to a later ClinVar frame may produce a different sample. The custom `search_results` metadata object is not a verbatim ESearch response; in particular, its `retmax` entry records the selected sample count rather than the actual 10,000-record page size used by the retrieval code.

## 4. RCV retrieval and SCV extraction

The selected VCV records yielded 1,836 unique RCV-to-VCV relationships: 874 BRCA1 and 962 BRCA2. The 1,836 RCV XML documents are distributed in the separate source-snapshot archive. They were used for SCV extraction and offline validation and are not tracked in the Git repository.

The collector extracts the RCV accession and version, aggregate germline classification and aggregate review status, then enumerates individual SCV assertions.

For each SCV, the inventory records:

- RCV and VCV identifiers and versions;
- submitter ID, organisation category and submitter type;
- classification type and value;
- classification status;
- individual review status;
- evaluation date;
- RCV aggregate classification and review status.

The main germline analysis table includes only SCVs containing a `GermlineClassification` element. The complete assertion inventory retains all SCV assertions, including those classified as oncogenicity, somatic clinical impact or with no recognised classification element.

The collection log contains 2,723 SCV assertions across 1,836 RCVs: 2,598 with germline classification elements and 125 without. The 125 assertions without germline classifications comprise 117 `none`, 2 `oncogenicity` and 6 `somatic_clinical_impact` records. Separately, 95 RCVs had zero germline SCVs. These counts describe different levels of the data hierarchy and should not be conflated.

## 5. Extraction and data-integrity validation

Two validation paths are retained.

### 5.1 Germline extraction comparison

An independent XML parsing diagnostic compared the 2,598 germline submission rows with SCVs parsed from all 1,836 cached XML files. It compared SCV accession, classification, individual review status and evaluation date, including blank dates.

The check found:

- zero missing XML matches;
- zero classification mismatches;
- zero review-status mismatches;
- zero evaluation-date mismatches;
- zero cases where a blank CSV date had a date in XML, or vice versa.

### 5.2 Complete assertion-inventory comparison

`scripts/validate_assertion_inventory.py` independently parses the cached XML using its own extraction implementation. It does not import the production collector or inventory builder.

It compares all 2,723 XML SCV assertions to all 2,723 inventory rows, including identifiers, submitter metadata, classification type/value/status, review status, evaluation date, aggregate classification and aggregate review status. It also compares the germline subset with the 2,598-row analysis submission table.

The recorded validation returned 16/16 passing checks, with zero missing or extra SCVs and zero field mismatches in both comparisons.

This validates consistency between the archived XML snapshot and derived tables. It is not a fresh independent retrieval from NCBI.

## 6. Classification harmonisation

Original classification labels are retained. Before mapping, labels are normalised for whitespace and compared case-insensitively.

The analysis mapping is:

| Analysis group | Recognised labels |
|---|---|
| `pathogenic_risk` | Pathogenic; Likely pathogenic; Pathogenic, low penetrance; Likely pathogenic, low penetrance; established risk allele; likely risk allele |
| `uncertain` | Uncertain significance; uncertain risk allele; VUS-high; VUS-mid; VUS-low |
| `benign` | Benign; Likely benign |

Empty labels, `not provided` and `no classification provided` are counted as unclassified. Non-empty labels not covered by the mapping are counted as unmapped.

Among the 2,598 germline SCVs, observed counts were:

| Group | Count |
|---|---:|
| Pathogenic/risk | 864 |
| Uncertain | 826 |
| Benign | 887 |
| Unclassified | 21 |
| Unmapped | 0 |
| **Total** | **2,598** |

The grouping is a project-defined simplification. `pathogenic_risk` combines conventional pathogenicity labels with risk-allele labels; it is not ClinVar's full classification framework and is not equivalent to an unchanged five-tier scheme. The observed dataset contained no unmapped non-empty germline classification labels.

## 7. RCV disagreement outcome

For each RCV, mapped classified SCVs are counted by analysis group. Unclassified and unmapped submissions are tracked separately.

The status assignment is:

1. **`not_assessable`**: fewer than two recognised classified submissions.
2. **`discordant`**: at least two recognised classified submissions map to more than one analysis group.
3. **`concordant`**: all submissions are mapped and classified, and all map to one group.
4. **`concordant_among_classified_submissions`**: mapped classified submissions agree, but one or more unclassified or unmapped submissions are also present.

A record with fewer than two recognised classified submissions is not treated as concordant. If two or more mapped submissions disagree, the RCV is discordant even when additional submissions are unclassified or unmapped.

Observed counts:

| RCV outcome | BRCA1 | BRCA2 |
|---|---:|---:|
| Concordant | 174 | 188 |
| Concordant among classified submissions | 2 | 0 |
| Discordant | 61 | 84 |
| Not assessable | 637 | 690 |

## 8. VCV-level outcomes and assessability

For each VCV, associated RCV outcomes are summarised.

- An RCV is considered assessable for the VCV summaries if its status is concordant, concordant among classified submissions, or discordant.
- A VCV is assessable if it has at least one such RCV.
- A VCV has observed disagreement if at least one associated RCV is discordant.
- The within-VCV discordance fraction is the number of discordant RCVs divided by the number of assessable RCVs for that VCV.

The VCV summary therefore distinguishes the existence of an assessable condition-specific record from whether any of its assessable RCVs exhibit disagreement.

## 9. Primary gene comparisons

Two gene-level comparisons were made:

1. Proportion of sampled VCVs that were assessable.
2. Proportion of assessable VCVs with at least one discordant RCV.

Fisher's exact tests were used for the corresponding 2 × 2 tables. Proportion confidence intervals and the confidence interval for the difference between independent proportions were calculated using Wilson/Newcombe methods. The odds ratio is reported as BRCA2 relative to BRCA1.

Holm step-down correction was applied across these two Fisher tests. This correction family contains these two primary VCV comparisons only; it is not a correction across all exploratory analyses in the project.

## 10. VCV opportunity analysis

Among assessable VCVs, the analysis compares:

- the number of assessable RCV opportunities per VCV;
- the within-VCV discordance fraction.

Two-sided Mann–Whitney U tests compare the distributions between genes. Holm correction is applied across these two exploratory Mann–Whitney tests.

For the difference in mean within-VCV discordance fraction (BRCA2 minus BRCA1), a percentile bootstrap was run for 10,000 iterations. Sampling was with replacement within each gene, with `random.Random(42)`. The 2.5th and 97.5th empirical percentile indices were used for the 95% interval.

The Mann–Whitney p-value and bootstrap interval do not test the same quantity: the former is a rank/distributional comparison; the latter estimates a difference in means. The test family is separate from the primary Fisher family. No project-wide multiplicity correction across every analysis was performed.

## 11. Review-status description and GEE

The **criteria-provided-or-higher review-status fraction** (stored in the column `criteria_reviewed_fraction`) is calculated for each RCV as follows: the numerator is the number of germline SCVs whose classification maps to one of the recognised project analysis groups (`pathogenic_risk`, `uncertain`, or `benign`) and whose individual SCV `ReviewStatus` is one of `criteria provided, single submitter`, `reviewed by expert panel`, or `practice guideline`. The denominator is the total number of germline SCVs whose classification maps to one of those recognised groups. The three included review statuses correspond to ClinVar's one-star, three-star, and four-star SCV review-status levels. Expert-panel and practice-guideline submissions have additional requirements beyond the single-submitter criteria-provided level. In this snapshot, the numerator is 2,259: 2,088 single-submitter criteria-provided SCVs, 171 expert-panel SCVs, and zero practice-guideline SCVs. The denominator is 2,577 recognised classified SCVs. The 317 classified SCVs with `no assertion criteria provided` and one flagged submission remain in the denominator but not the numerator. The 21 `no classification provided` submissions are excluded from the classified denominator. The fraction is blank when the denominator is zero. This is an operational review-status measure, not a direct measure of evidence quality, evidence strength, or biological certainty.

### Primary GEE analysis

The GEE input table contains 1,836 RCV rows. The primary model retains only records labelled `concordant` or `discordant`:

- 507 RCV observations;
- 282 clusters defined by gene plus VCV accession;
- 362 concordant outcomes;
- 145 discordant outcomes.

The 1,327 not-assessable and 2 partially concordant RCVs are excluded from the primary model.

The binary outcome is 1 for discordant and 0 for concordant. Predictors are:

- gene indicator (BRCA2 versus BRCA1);
- criteria-provided-or-higher review-status fraction multiplied by 10, so its coefficient corresponds to a 10-percentage-point increase;
- natural logarithm of the classified SCV count.

The model uses a binomial family, logit link, exchangeable working correlation structure, VCV-level clustering and robust covariance estimation.

### Interpretation and dependency

The criteria-provided-or-higher review-status fraction and disagreement outcome are derived from the same underlying submissions. This creates potential dependence and ascertainment concerns. The GEE is an adjusted association model, not a causal analysis. Review status should not be described as a measure of evidence quality.

Sensitivity analyses vary the review-status specification and working correlation, and include a partial-concordance sensitivity. The borderline p = 0.047 observed in one binary sensitivity specification is exploratory and is not used as confirmatory evidence.

## 12. Missing data

Missing values are retained rather than imputed.

- 111 of the 2,598 germline submission rows have no evaluation date in the corresponding XML.
- 95 RCV records have no germline SCVs and therefore lack aggregate germline classification and review status in the collection log.
- The criteria-provided-or-higher review-status fraction is blank for 112 RCVs with zero classified SCVs; its denominator is zero, and these records are not assessable.
- Review-status profiles are blank for 95 RCVs with zero germline SCVs.
- The complete assertion inventory has 117 blank classification values among `none` assertions, as expected from the absence of a recognised classification element.

These blanks have different meanings. They are not interchangeable and should not be recoded as zero or as concordant.

## 13. Software and execution notes

Exact dependencies are pinned in `requirements.txt`. Tests use Python's `unittest` framework.

Collection scripts query the live NCBI service and write to fixed paths. Running them creates a new retrieval and may replace the included JSON/XML or processed files. For analysis of the archived snapshot, use the bundled files and perform any full regeneration in a disposable clone or copy of the repository.

The independent inventory validator is intentionally separate from the collector's extraction implementation. The inventory builder is a convenience rebuild utility and does import collector functions; it should not be described as an independent validation.
