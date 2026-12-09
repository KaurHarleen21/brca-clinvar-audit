# BRCA1 ClinVar Pilot Findings
Historical pilot only. The 20 VCVs were selected from conflict-enriched candidates, not by random sampling. The results describe this pilot and must not be used to estimate BRCA1 disagreement prevalence or combined with the expanded random-sample study.

## Research question

How do genetic variant classification disagreements vary across BRCA1 submissions, and what relationship do these disagreements have with evidence-review status?

## Dataset and approach

This pilot examines BRCA1 records retrieved from NCBI ClinVar.

The analysis uses three ClinVar record levels:

- **VCV:** Variant-level record.
- **RCV:** Variant and condition-specific record.
- **SCV:** Individual submitter-level record.

Classification comparisons are performed within the same RCV record to avoid comparing submissions associated with different conditions.

Pathogenic and Likely pathogenic classifications are grouped as `pathogenic`. Uncertain significance is grouped as `uncertain`, while Benign and Likely benign are grouped as `benign`.

The original submitted classification is retained separately from the mapped classification group.

## Pilot overview

| Metric | Result |
|---|---:|
| Unique RCV records examined | 44 |
| Individual SCV submissions | 47 |
| Discordant RCV records | 3 |
| Not assessable RCV records | 41 |
| Concordant RCV records | 0 |
| Failed RCV records | 0 |

A record is considered discordant when at least two recognized submissions within the same RCV map to different classification groups.

Records with fewer than two recognized classified submissions are marked `not_assessable`. They are not treated as concordant.

## Verified discordant records

### 1. RCV003644672

- Variant: NM_007294.4(BRCA1):c.4358-31_4358-27del
- Condition: Hereditary breast ovarian cancer syndrome
- Aggregate review status: Criteria provided, conflicting classifications.

| SCV accession | Classification | Review status | Evaluation date |
|---|---|---|---|
| SCV004464219.3 | Pathogenic | Criteria provided, single submitter | 2025-12-02 |
| SCV007113762.1 | Uncertain significance | Criteria provided, single submitter | 2025-11-18 |

### 2. RCV004018019

- Variant: NM_007294.4(BRCA1):c.664A>T (p.Lys222Ter)
- Condition: Hereditary breast ovarian cancer syndrome
- Aggregate review status: Criteria provided, conflicting classifications.

| SCV accession | Classification | Review status | Evaluation date |
|---|---|---|---|
| SCV004847900.1 | Likely Pathogenic | Criteria provided, single submitter | 2019-10-14 |
| SCV007454033.1 | Uncertain significance | Criteria provided, single submitter | 2025-04-09 |

### 3. RCV005527493

- Variant: NM_007294.4(BRCA1):c.2295G>C (p.Glu765Asp)
- Condition: Hereditary cancer-predisposing syndrome
- Aggregate review status: Criteria provided, conflicting classifications.

| SCV accession | Classification | Review status | Evaluation date |
|---|---|---|---|
| SCV006198442.1 | Uncertain significance | Criteria provided, single submitter | 2025-04-11 |
| SCV006324933.1 | Likely benign | Criteria provided, single submitter | 2025-04-09 |

## Preliminary observations

Three RCV records in the pilot contain multiple recognized submissions with different classification groups.

The disagreements observed include:

- Pathogenic versus Uncertain significance.
- Likely pathogenic versus Uncertain significance.
- Uncertain significance versus Likely benign.

All six individual submissions have the review status `criteria provided, single submitter`, while the corresponding aggregate RCV records report conflicting classifications.

The evaluation dates vary between submissions. These dates describe when submitters last evaluated their records; this pilot does not establish that evaluation timing caused or explains the disagreements.

## Limitations

1. The pilot uses preselected aggregate-conflict candidates and is not a representative sample of all BRCA1 variants.
2. The 41 not-assessable records do not demonstrate classification agreement.
3. Submitter classifications are reported values, not independent assessments of the underlying evidence.
4. The classification grouping is a simplified comparison method and does not reproduce the complete ClinVar aggregation algorithm.
5. The pilot is exploratory and does not establish the correctness of any individual classification.
6. The results are not intended for clinical interpretation or diagnostic decision-making.

## Conclusion

This preliminary BRCA1 pilot identified three RCV records with discordant submitter classifications among 44 examined records.

The findings demonstrate how classifications can differ between submitters even when their records have the same condition-specific variant context.

A larger and more systematically selected dataset is needed before drawing broader conclusions about the frequency or characteristics of classification disagreement.