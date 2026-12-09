# BRCA ClinVar Audit: Submitter-reported classification disagreement in BRCA1 and BRCA2

**Exploratory computational biology research report**

## Abstract

Clinical variant interpretation is represented in ClinVar through individual submitter assertions and aggregate records at variant and variant–condition levels. Multiple submissions associated with the same variant–condition record may report different classifications. This project audits these disagreements in sampled BRCA1 and BRCA2 ClinVar records and explores their relationship with review-status characteristics and submission counts.

A simple random sample of 400 VCV records was selected for each gene from historical ClinVar single-gene query frames using seed 42. The selected variants linked to 1,836 RCV records and 2,598 germline SCV submissions. A complete inventory contained 2,723 SCV assertions across four classification types. Original germline classification labels were retained and mapped to three analytical groups for within-RCV disagreement assessment. XML-to-table validation independently compared all 2,723 assertions and found no missing, extra or mismatched records.

Among the 1,836 RCVs, 145 were discordant, 362 concordant, 2 concordant among classified submissions, and 1,327 not assessable. BRCA2 had higher VCV assessability than BRCA1 (39.25% vs 31.25%; difference 8.00 percentage points, 95% CI 1.38 to 14.52; Holm-adjusted Fisher p = 0.043405). The difference in the proportion of assessable VCVs with at least one discordant RCV was not statistically significant (46.50% vs 36.80%; difference 9.70 percentage points, 95% CI −1.89 to 20.82; Holm-adjusted p = 0.115147).

An exploratory opportunity analysis found a higher mean within-VCV discordance fraction for BRCA2 (40.55%) than BRCA1 (27.43%); the difference in means was 13.13 percentage points (bootstrap 95% CI 3.20 to 23.11). The corresponding Mann–Whitney result was p = 0.024052 and Holm-adjusted p = 0.048104 within the two-test opportunity-analysis family. A primary binomial GEE included 507 concordant or discordant RCVs clustered within 282 VCVs. Gene and continuous criteria-provided-or-higher review-status fraction were not statistically significant in that model; log classified SCV count showed a positive association (OR 2.296, 95% CI 1.444–3.651, p = 0.000443).

These results describe a sampled ClinVar snapshot and are exploratory. They do not establish causality, determine biological truth or provide clinical guidance.

## 1. Introduction

ClinVar is a public archive of variant interpretations and their relationships to health conditions. Its record hierarchy distinguishes a variant-level aggregate (VCV), a variant–condition aggregate (RCV) and an individual submitter assertion (SCV). This hierarchy matters when studying disagreement: assertions about different conditions should not be treated as direct contradictions.

BRCA1 and BRCA2 are clinically important genes with extensive submitted variant interpretation records. This project uses their ClinVar submissions to examine the distribution of agreement and disagreement within condition-specific records and to explore whether review-status characteristics and submission counts are associated with the observed outcomes.

The project is an audit of submitter-reported interpretations, not an adjudication of pathogenicity. Agreement does not prove correctness, and disagreement does not prove that any particular assertion is wrong.

## 2. Materials and methods

### 2.1 Data retrieval and sampling

Separate ClinVar single-gene searches were used for BRCA1 and BRCA2. Historical sampling-frame sizes were 14,136 and 22,062 records, respectively. The full UID lists were retrieved using ESearch pagination (`retmax=10000`, advancing `retstart`) and numerically sorted. A simple random sample of 400 UIDs without replacement was selected per gene using seed 42. ESummary records were retrieved for the selected UIDs.

The saved sampling files preserve the selected UIDs, sample order, query, retrieval timestamp, frame size, seed and variant summary records. An 800-row sampling manifest was generated and audited against the archived JSON: all UIDs, VCV accessions, versions and variant titles matched.

The full ordered historical sampling frames were not archived. The selected sample is identifiable from the saved files, but the exact sample cannot necessarily be recreated by applying seed 42 to a later, changed ClinVar frame.

### 2.2 RCV and SCV collection

The 800 selected VCVs yielded 1,836 unique RCV-to-VCV relationships (874 BRCA1; 962 BRCA2). Cached XML was available for all 1,836 RCVs.

Individual SCV assertions were extracted from the XML. The main submission dataset retained SCVs with a germline classification element (2,598 records: 1,193 BRCA1; 1,405 BRCA2). A separate inventory retained all 2,723 SCV assertions: 2,598 germline, 117 without a recognised classification element, 2 oncogenicity and 6 somatic clinical-impact assertions.

There were 95 RCVs with no germline SCVs. This is a separate record-level count from the 125 SCV assertions without a germline classification element.

### 2.3 Data validation

An independent XML parsing diagnostic compared all 2,598 germline submission rows to the cached XML, including classification, review status and evaluation dates. It found zero missing matches and zero mismatches, including for blank evaluation dates.

A separate validator independently parsed all 1,836 XML files and compared all 2,723 SCV assertions with the assertion inventory. It checked identifiers, submitter fields, classification type and status, classification, review status, evaluation date and aggregate fields. All 16 checks passed: zero missing records, zero extra records and zero field mismatches. The 2,598-row germline subset also matched the main submission CSV exactly.

These checks establish consistency against the archived XML snapshot; they are not a fresh independent retrieval from NCBI.

### 2.4 Classification harmonisation

The original labels were retained. For the disagreement audit, labels were normalised for whitespace and case and mapped to three project-defined groups:

- `pathogenic_risk`: Pathogenic, Likely pathogenic, Pathogenic low penetrance, Likely pathogenic low penetrance, established risk allele and likely risk allele.
- `uncertain`: Uncertain significance, uncertain risk allele and VUS-high/mid/low.
- `benign`: Benign and Likely benign.

Empty values, `not provided` and `no classification provided` were counted as unclassified; non-empty values outside the mapping were counted as unmapped.

Among 2,598 germline submissions, counts were 864 pathogenic/risk, 826 uncertain, 887 benign and 21 unclassified; no unmapped non-empty labels were observed. The `pathogenic_risk` group combines pathogenicity and risk-allele terms and is an analytical simplification, not ClinVar's native full classification system.

### 2.5 RCV disagreement definition

Disagreement was assessed within each RCV.

- Fewer than two recognised classified submissions: `not_assessable`.
- At least two recognised classified submissions spanning more than one mapped group: `discordant`.
- All submissions mapped and classified to one group: `concordant`.
- Classified submissions agreed but at least one submission was unclassified or unmapped: `concordant_among_classified_submissions`.

Not-assessable records were not treated as concordant.

### 2.6 VCV-level definitions

An RCV was included among assessable RCV opportunities if it was concordant, concordant among classified submissions, or discordant. A VCV was assessable if it had at least one such RCV. A VCV had observed disagreement if any linked RCV was discordant. The within-VCV discordance fraction was discordant RCV count divided by assessable RCV count.

### 2.7 Statistical methods

The two primary VCV comparisons were Fisher exact tests: VCV assessability and discordance among assessable VCVs. Wilson/Newcombe methods were used for proportion and difference confidence intervals. Odds ratios are reported as BRCA2 versus BRCA1. Holm correction was applied across these two Fisher tests.

An exploratory opportunity analysis compared assessable RCV counts per VCV and within-VCV discordance fractions using two-sided Mann–Whitney U tests. Holm correction was applied across these two exploratory tests. The difference in mean within-VCV discordance fraction was estimated using a 10,000-iteration percentile bootstrap, resampling independently within each gene with seed 42. The Mann–Whitney p-value compares rank/distributional patterns; the bootstrap interval estimates a difference in means.

Review-status association was modelled using a binomial logit GEE with exchangeable working correlation, robust covariance and clusters defined by gene plus VCV. The binary outcome was discordant (1) versus concordant (0). Predictors were gene (BRCA2 vs BRCA1), criteria-provided-or-higher review-status fraction scaled per 10 percentage points, and natural log of classified SCV count.

The **criteria-provided-or-higher review-status fraction** (stored in the column `criteria_reviewed_fraction`) is calculated for each RCV as follows: the numerator is the number of germline SCVs whose classification maps to one of the recognised project analysis groups (`pathogenic_risk`, `uncertain`, or `benign`) and whose individual SCV `ReviewStatus` is one of `criteria provided, single submitter`, `reviewed by expert panel`, or `practice guideline`. The denominator is the total number of germline SCVs whose classification maps to one of those recognised groups. The three included review statuses correspond to ClinVar's one-star, three-star, and four-star SCV review-status levels. Expert-panel and practice-guideline submissions have additional requirements beyond the single-submitter criteria-provided level. In this snapshot, the numerator is 2,259: 2,088 single-submitter criteria-provided SCVs, 171 expert-panel SCVs, and zero practice-guideline SCVs. The denominator is 2,577 recognised classified SCVs. The 317 classified SCVs with `no assertion criteria provided` and one flagged submission remain in the denominator but not the numerator. The 21 `no classification provided` submissions are excluded from the classified denominator. The fraction is blank when the denominator is zero. This is an operational review-status measure, not a direct measure of evidence quality, evidence strength, or biological certainty.

The GEE retained only concordant and discordant RCVs. Not-assessable and partially concordant records were excluded. Sensitivity analyses examined alternative review-status specifications and working correlation structures.

## 3. Results

### 3.1 RCV disagreement outcomes

| RCV outcome | BRCA1 | BRCA2 | Total |
|---|---:|---:|---:|
| Concordant | 174 | 188 | 362 |
| Concordant among classified submissions | 2 | 0 | 2 |
| Discordant | 61 | 84 | 145 |
| Not assessable | 637 | 690 | 1,327 |
| **Total** | **874** | **962** | **1,836** |

### 3.2 VCV assessability and discordance

BRCA1 had 125 assessable VCVs out of 400 (31.25%); BRCA2 had 157 out of 400 (39.25%). The BRCA2-minus-BRCA1 difference was 8.00 percentage points (95% Newcombe CI 1.38 to 14.52), with OR 1.4214 and Fisher p = 0.021702 (Holm-adjusted p = 0.043405).

Among assessable VCVs, 46 of 125 BRCA1 VCVs (36.80%) and 73 of 157 BRCA2 VCVs (46.50%) had at least one discordant RCV. The difference was 9.70 percentage points (95% CI −1.89 to 20.82), OR 1.4925, Fisher p = 0.115147 (Holm-adjusted p = 0.115147). This difference was not statistically significant.

### 3.3 Opportunity analysis

The mean assessable RCV count per assessable VCV was 1.896 for BRCA1 and 1.732 for BRCA2. The Mann–Whitney p-value was 0.185602 (Holm-adjusted p = 0.185602).

The mean within-VCV discordance fraction was 27.43% for BRCA1 and 40.55% for BRCA2, with median 0% in both groups. The mean difference was +13.13 percentage points (BRCA2 minus BRCA1), with a percentile bootstrap 95% CI of +3.20 to +23.11 percentage points. The Mann–Whitney p-value was 0.024052 (Holm-adjusted p = 0.048104) within the two-test opportunity family. This is an exploratory result; the rank-based test and mean-difference bootstrap interval describe different quantities.

### 3.4 Review-status GEE

The primary GEE included 507 observations in 282 VCV clusters: 235 BRCA1 observations (174 concordant, 61 discordant) and 272 BRCA2 observations (188 concordant, 84 discordant). It excluded 1,327 not-assessable and 2 partially concordant RCVs from the full 1,836-record RCV dataset.

| Predictor | OR | 95% CI | p-value |
|---|---:|---:|---:|
| BRCA2 vs BRCA1 | 1.532 | 0.977–2.401 | 0.063 |
| criteria-provided-or-higher review-status fraction per 10 percentage-point increase | 1.080 | 0.986–1.183 | 0.099 |
| Log classified SCV count | 2.296 | 1.444–3.651 | 0.000443 |

Gene and continuous criteria-provided-or-higher review-status fraction did not reach the conventional 0.05 threshold in the primary model. Classified SCV count had a positive adjusted association. The binary review-status sensitivity model produced a borderline p = 0.047 for its review-status term, but this finding is exploratory and not robust enough to present as confirmatory evidence.

## 4. Discussion

The sampled BRCA2 VCVs had higher assessability than the sampled BRCA1 VCVs. This indicates that the sampled BRCA2 records more often had at least one linked RCV with enough recognised classified submissions for the project's operational comparison. It does not establish a higher underlying biological disagreement rate.

The primary VCV-level comparison did not show a statistically significant difference in the proportion of assessable VCVs with any discordant RCV after correction. The opportunity analysis suggested a difference in the distribution of within-VCV discordance fractions, but this analysis is exploratory, both gene-specific medians were zero, and the result should be interpreted alongside the skewed/tied distributions and the limited correction family.

In the primary GEE, the criteria-provided-or-higher review-status fraction and gene indicator were not statistically significant after adjustment. The positive association for log classified submission count may reflect more opportunity to observe disagreement when more submissions are available; it does not show that a greater number of submissions causes disagreement.

Review status reflects the review/criteria status recorded for a submission and should not be equated with evidence quality. Further, the criteria-provided-or-higher review-status fraction and disagreement outcome are derived from the same SCV records, so their relationship may be affected by dependence or ascertainment.

## 5. Limitations

1. The complete ordered historical UID sampling frames were not archived. The selected sample is identifiable, but seed 42 cannot ensure recreation against a later ClinVar snapshot.
2. The study samples ClinVar single-gene query frames; it is not a population-based estimate and should not be generalised to all BRCA variants.
3. The classification groups are project-defined simplifications. The pathogenic/risk group combines pathogenicity and risk-allele labels.
4. A substantial fraction of RCVs were not assessable under the operational requirement of at least two recognised classified submissions.
5. There are 111 missing germline evaluation dates; these were retained as missing.
6. Review status is not a direct measure of evidence quality, and assertion criteria do not establish biological validity.
7. The GEE analysis is restricted to 507 concordant or discordant records and excludes not-assessable and partially concordant RCVs.
8. The GEE predictor and outcome are derived from the same underlying submissions, which creates potential dependence and ascertainment concerns.
9. Multiple-testing correction was applied within two separate two-test families, not across all analyses in the project.
10. The analysis is observational and does not establish causality, adjudicate pathogenicity or support clinical decision-making.
11. Results reflect an archived ClinVar snapshot; a fresh retrieval may differ.

## 6. Conclusion

In this sample of ClinVar records, BRCA2 had higher VCV assessability than BRCA1. The primary comparison did not establish a statistically significant difference in discordance among assessable VCVs. An exploratory opportunity analysis indicated a higher mean within-VCV discordance fraction in BRCA2, while the primary GEE found a positive association with the number of classified submissions but no statistically significant association for the continuous criteria-provided-or-higher review-status fraction or gene indicator.

The project demonstrates a traceable workflow for sampling, archived XML processing, SCV extraction, classification harmonisation, disagreement auditing, statistical modelling and independent table validation. Its conclusions are limited to the sampled ClinVar snapshot and should not be interpreted as clinical or biological adjudication.
