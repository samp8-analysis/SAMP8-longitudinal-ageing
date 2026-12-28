# Input data

The analysis requires a local Excel workbook named `cognitive_physical_data.xlsx`. It is not included in this repository; obtain the data separately with the appropriate research-group permission.

The workbook must contain these worksheets:

| Worksheet | Paired observations |
|---|---:|
| `Absolute grip strength_SA` | 38 |
| `Absolute grip strength_DI` | 37 |
| `Relative grip strength_SA` | 38 |
| `Relative grip strength_DI` | 37 |

Each worksheet contains the columns `Mouse ID`, `Sex`, `Age (weeks)`, followed by grip strength and the cognitive outcome. Additional precomputed predictor columns may be present and are used for validation; they are not required for model fitting.

The expected cohort is ten mice (five per sex), with matched assessments at 12, 16, 25 and 37 weeks. Grip strength must be positive and numeric; spontaneous alternation is expressed from 0 to 100, and NOR discrimination index from -1 to 1. Missing or invalid paired records are not imputed.

Place the workbook in this directory or provide its path to `scripts/run_analysis.R`. The `.gitignore` excludes Excel and CSV files in this directory to prevent accidental publication of research data.
