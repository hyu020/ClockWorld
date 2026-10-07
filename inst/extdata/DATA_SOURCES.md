# Example data

Source: [GSE141682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141682),
public since 2020-12-31; GEO last updated 2021-01-02. Included samples: all 42
whole-blood samples, 18–62 years, 21 female and 21 male, EPIC v1. Public GSM IDs
are retained. Only model CpGs and non-identifying sample descriptors are included.

Beta values are derived from the public IDATs using minfi preprocessNoob,
dyeMethod = single, rather than the original GEO ChAMP/BMIQ sample-table values.
All samples passed the retained detection-p quality criteria and have finite
values for the 167 CpGs. No samples were selected by prediction error.
No raw IDATs or full methylation matrices are distributed.

example_beta.csv is CpG-by-sample; example_metadata.csv supplies chronological
age in years and sample IDs; example_expected.csv contains strict predictions,
DeltaAge and within-whole-cohort ResidualEAA. The R data object includes the same
values. These small files demonstrate software use, not new clinical validation.

GC160 uses 160 raw-beta coefficients and intercept 23.0109946392448.
GC12 uses its independent 12 raw-beta coefficients and intercept
-7.554587457206566. Frozen source export date: 2026-10-06.
The two coefficient files include their original training medians.
The package tag fixes their exact numerical values.

The source repository includes data-raw/build_example.R to rebuild this subset
from the processed project matrices and original sample metadata.
