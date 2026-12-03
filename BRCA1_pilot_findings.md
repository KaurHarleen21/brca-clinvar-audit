# BRCA1 Pilot Audit

## Dataset

The first round of analysis focused on selected BRCA1 records from NCBI ClinVar.

Candidate VCV records were selected based on the aggregate classification "Conflicting classifications of pathogenicity". The associated RCV records were then retrieved and inspected individually.

The audit covered:

- 44 unique RCV records
- 47 SCV submissions
- 3 RCV records containing multiple distinct classifications

## Records with different classifications

The following records contained different classifications among submissions associated with the same RCV.

| RCV accession | Variant | Associated condition | Classifications |
|---|---|---|---|
| RCV003644672 | c.4358-31_4358-27del | Hereditary breast ovarian cancer syndrome | Pathogenic / Uncertain significance |
| RCV004018019 | c.664A>T (p.Lys222Ter) | Hereditary breast ovarian cancer syndrome | Likely pathogenic / Uncertain significance |
| RCV005527493 | c.2295G>C (p.Glu765Asp) | Hereditary cancer-predisposing syndrome | Uncertain significance / Likely benign |

The corresponding SCV submissions were:

- RCV003644672: SCV004464219.3, SCV007113762.1
- RCV004018019: SCV004847900.1, SCV007454033.1
- RCV005527493: SCV006198442.1, SCV006324933.1

## Review status

All three RCV records had the aggregate review status:

`criteria provided, conflicting classifications`

The individual SCV submissions had the review status:

`criteria provided, single submitter`

I also noticed a difference in the evaluation dates for RCV004018019:

- SCV004847900.1: 14 October 2019
- SCV007454033.1: 9 April 2025

This is worth examining in the larger analysis, although the date difference alone does not explain the disagreement.

## Notes and limitations

The three records identified in this pilot contain different classifications for the same variant-condition record.

An important point is that the candidate records were selected using ClinVar's aggregate conflicting-classification status. Therefore, the current dataset cannot be used to estimate how common classification disagreements are across all BRCA1 records.

The analysis also records submitted classifications; it does not independently assess the biological evidence supporting them.

These results are preliminary and should be interpreted within the limits of the selected dataset.

## Files used

- `data/processed/brca1_conflict_candidates_pilot.csv` – selected BRCA1 candidate records.
- `data/processed/brca1_rcv_audit.csv` – extracted SCV submissions and associated review information.
- `data/raw/rcv_records/` – retrieved ClinVar RCV XML records.
- `scripts/audit_rcv_conflicts.py` – script used for the RCV-level audit.