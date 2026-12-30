# Independent HeLa mRNA decay transfer

Development uses the Arango et al. WT BRIC estimates already retained
in `data/mrna/arango_wt_half_lives.csv.gz`. The target is
[Hochstoeger et al., Science Advances 2024](https://doi.org/10.1126/sciadv.adi7830),
[article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10871529/), Table S4
in the [supplementary archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC10871529.1/sciadv.adi7830_tables_s1_s3_to_s6.zip).
The article reports 9,837 transcripts with R² ≥ 0.75 in all conditions,
excluding pseudogenes. This all-condition selection can bias coverage
of WT estimates. The published global median was about 4 h, already
known before forecast freeze.

The SLAM-seq experiment uses HeLa-11ht WT and LARP1 knockout cells.
Only WT is eligible. Canonical and 5′TOP reporter clones are two
biological replicates, with approximately three day replicates at
0, 2, 4, 6, 9 and 12 h after the label chase. They are engineered
clones, so transfer to ordinary parental HeLa has context uncertainty.
The authors fit converted-read fractions jointly across day replicates
within each clone. Do not treat days or clones as independent genes.

A declining converted fraction can include dilution by newly made
unlabeled RNA as well as degradation. Under balanced growth and stable
total RNA per cell, the apparent rate is intrinsic degradation plus
population growth. The target growth rate is unreported. The primary
comparison is apparent to apparent. A conditional intrinsic scenario
subtracts the same borrowed growth once and floors at zero. Changes
in RNA per cell, labeling, RNA processing, growth and assay methods
can invalidate this simple correction. A 24 h cap in Arango is a
censored value, excluded from the primary matched comparison.

Run `PYTHONPATH=src:. python -B -m calibration.hela.rna_decay freeze`
before opening the target table. Forecasts cover all uniquely mapped
positive Arango symbols, with capped rows flagged. The fixed baseline
is the median uncapped development rate. Source and target matches
must be unique by approved gene symbol. Primary metrics compare the
same matched uncapped genes, using one mean target rate per gene.

## Release and interpretation

The supplement is extracted with
`python extract_hochstoeger.py sciadv.adi7830_tables_s1_s3_to_s6.zip`.
The archive SHA-256 is
`c0b18db8f20be856b6d55a408d4fa8e2609331bbac06b2a9e0bfdd17810ed727`.
Only Table S4's WT columns and gene identifiers are retained. The
published workbook supplies both minute and hour columns. The source's
average column averages half-lives, whereas the locked comparison
averages the two rates. Each gene receives one weight.

Run `PYTHONPATH=src:. python -B -m calibration.hela.rna_decay release`
after the forecast is frozen. This scores the original forecast and
median on exactly the same genes. A post-release exploratory revision
shrinks log rates toward the fixed development median. Five folds
group numbered gene-symbol families by a deterministic hash. This
reduces leakage within common numbered families, but cannot separate
all biological dependencies. The fitted all-target coefficient is
available in `frozen/rna_decay/revision_candidate.json` and needs a
new independent study to assess its transfer.

The runtime function
`runs.hela.rna_decay.conditional_intrinsic_loss` subtracts an assumed
source growth rate from the apparent source rate. It returns None for
unknown or, by default, censored estimates. The optional censoring
policies use the published rate bound or the development median as a
scenario. The optional exploratory weight is post-release. The separate
`replacement_h_inv` adds the requested model growth rate once.
Neither function changes the existing transcript stock or synthesis
process.
