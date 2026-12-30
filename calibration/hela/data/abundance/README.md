## HeLa chain counts

These are extracted fields from [Dolgalev et al., IJMS 2023](https://doi.org/10.3390/ijms24032081), [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC9916689.1/ijms-24-02081-s001.zip), distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Workbook `Table S3.xlsx`, sheet `HeLa`. The row number points to the exact original entry. Raw columns are study estimates of whole-cell copies, not counts of active enzymes. Blank cells signify missing observations. The original gene field may use an earlier name, such as C9orf64 for QNG1.

| ID | Study | Original supplement identified in Table S1 | Use |
|---|---|---|---|
| NA11 | Nagaraj et al., 2011 | S7 | development |
| WI12 | Wiśniewski et al., 2012 | S7 | development |
| KU14 | Kulak et al., 2014 | Table 1 | development |
| HE15 | Hein et al., 2015 | S3 | development |
| IT16 | [Itzhak et al., 2016](https://doi.org/10.7554/eLife.16950) | File 1 | development |
| BJ17 | [Bekker-Jensen et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28601559/) | S3 | withheld |
| MO21 | [Morgenstern et al., 2021](https://doi.org/10.1016/j.cmet.2021.11.001) | S4 | withheld |

The two compressed extracts keep only rows detected in at least one of their respective studies. The extractor reads the first ten worksheet columns in development, excluding the later studies and the combined estimate. It reads the reserved columns separately with `--release`. Earlier project notes had seen the combined estimates of a few proteins. Composition, absolute scales and analytical biases differ between preparations. Study-level transfer is the unit of comparison.

A budget of 225 pg is 90% of 250 pg total protein. The former is a rounded proxy for mapped mass based on the assigned copy fraction in S1. The latter is Dolgalev's midpoint of prior 200–300 pg estimates. Each study is normalized to the budget before taking a median, then the vector of medians across the union is rescaled to that budget. The development comparison selects the best mass-constrained method by median log₂ error after removing each evaluation study's common shift. This centering diagnostic never rescales forecasts. Absolute errors use the raw reported values. `study_min` and `study_max` cover the individual normalized columns before the final common rescaling. A single detection conveys no evidence about spread. Fold bands are the average across development studies of within-study error quantiles. They give empirical context, with no guarantee of calibrated coverage.

[Static links](../../tools/stock_index.py) require a literal protein stock, an accession or matching gene in the same file, and a direct starting entry. The declaration gives the module in `runs/contributions` and the original line. The compartment is the source expression. Ambiguous matches are excluded. This is a conservative subset and misses aliases, computed names and complexes. In particular, LDHA chains and GLUT1 surface transport require explicit treatment. Neither a match nor a concentration estimate proves activity. No arbitrary SC03 unit is converted to a count across the full catalog.
