# BRCA ClinVar Audit

An exploratory bioinformatics project investigating differences in submitter-reported genetic variant classifications in NCBI ClinVar, focusing on BRCA1 and BRCA2.

## Research question

How do genetic variant classification disagreements vary across BRCA1 and BRCA2 submissions, and what relationship do these disagreements have with evidence-review status?

## Project overview

ClinVar is a public database that collects information about genetic variants and their relationships with human health.

This project uses ClinVar records to examine differences between individual submitter classifications and explore how these differences appear in variant-level and condition-specific records.

The analysis distinguishes three record levels:

- **VCV:** Variant-level record.
- **RCV:** Variant and condition-specific record.
- **SCV:** Individual submitter-level record.

Classification comparisons are performed within the same RCV to avoid comparing submissions associated with different conditions.

## Current progress: BRCA1 pilot

The current pilot examined 44 unique BRCA1 RCV records and extracted 47 individual SCV submissions.

| Result | Count |
|---|---:|
| RCV records examined | 44 |
| SCV submissions extracted | 47 |
| Discordant RCV records | 3 |
| Not-assessable RCV records | 41 |
| Concordant RCV records | 0 |
| Failed records | 0 |

Three discordant records were identified:

- RCV003644672
- RCV004018019
- RCV005527493

The three records contain differences between submitter-reported classification groups.

These are preliminary findings from a preselected pilot dataset, not estimates of disagreement prevalence across all BRCA1 variants.

## Classification approach

For exploratory comparison, classifications are mapped into broader groups:

| Original classifications | Analysis group |
|---|---|
| Pathogenic, Likely pathogenic | pathogenic |
| Uncertain significance | uncertain |
| Benign, Likely benign | benign |

Original classifications are retained separately.

An RCV is labelled discordant when at least two recognized classified submissions within that same RCV map to different groups.

Records with fewer than two recognized classified submissions are labelled `not_assessable`, rather than concordant.

This simplified grouping is not a reproduction of ClinVar's complete aggregate classification methodology.

## Repository structure

```text
brca-clinvar-audit/
│
├── scripts/
│   ├── fetch_clinvar.py
│   ├── parse_rcv_submissions.py
│   ├── collect_pilot_submissions.py
│   ├── inspect_conflict_candidates.py
│   └── audit_rcv_conflicts.py
│
├── data/
│   ├── raw/
│   └── processed/
│
├── BRCA1_pilot_findings.md
├── README.md
└── LICENSE
```

## Running the analysis

Create and activate a Python virtual environment, then install the required dependency:

```bash
pip install requests
```

Run the audit:

```bash
python scripts/audit_rcv_conflicts.py
```

The processed audit output is saved to:

```text
data/processed/brca1_rcv_audit.csv
```

Raw ClinVar records are not included in the public repository and can be retrieved using the collection scripts.

## Data source

NCBI ClinVar.

## Limitations

- The current BRCA1 pilot uses preselected aggregate-conflict candidates.
- The pilot is not representative of all BRCA1 variants.
- Not-assessable records must not be interpreted as concordant.
- Submitter classifications are reported assessments, not independent determinations of truth.
- Evaluation dates do not establish why classifications differ.
- The analysis is exploratory and is not intended for clinical diagnosis or treatment decisions.

## Planned work

- Expand the analysis to BRCA2.
- Develop a systematic sampling strategy.
- Strengthen classification and review-status analysis.
- Add statistical analysis and visualizations.
- Improve automated validation and testing.
- Prepare a reproducible research report.

## License

MIT License.