# Conditional HeLa template stocks

The optional estimator in `runs/hela/template_estimate.py` takes the existing
translation program and returns a cohort-count vector and provenance. It leaves
protein synthesis flux, energetic demand, speed and ribosome abundance to their
existing owners. The returned vector is not installed in the cell.

## Inputs and scenarios

The frozen features are the earlier Nagaraj stock and family-held-out
Nagaraj/ENCODE predictions in
`outputs/absolute_translation/crossfit_forecasts.csv.gz`. The source and
coefficients are documented in `data/absolute_translation`. Those forecasts
were fitted using Battich et al. HeLa Kyoto bDNA-smFISH spots
(doi:10.1038/nmeth.2657), with the scored gene's symbol-stem family held out.
They are exploratory after release of that study. No measurements are fitted
by this estimator. Unique protein symbols and the turnover classification
define bulk groups, with ambiguous, unmapped and mitochondrial symbols
assigned to the effective unassigned group. This mapping is approximate.

The focused scenario changes explicit stocks and rescales the original bulk
groups to maintain total RNA. The global scenario aggregates all available
gene forecasts into program cohorts, rescales their sum to the program's
total, and retains the original program stock for unsupported cohorts before
normalizing. The global option preserves gene proportions within each cohort.
Global rescaling changes the absolute calibration of the spot forecasts.
The raw, midpoint, Nagaraj-only regression, ENCODE regression and
ENCODE-plus-length regression are all available.

At speed v in amino acids/s and synthesis J in chains/h, required occupied
ribosomes are J times length / (3600 v). Capacity is templates times active
fraction times length / spacing, with the program's assumed spacing in
amino acids per ribosome. The default ceiling of 0.99 leaves 1% headroom.
The projection minimizes generalized KL displacement from the prior subject
to the cohort lower bounds and fixed total. Unbound cohorts retain their
relative proportions. This is a conditional continuous packing approximation,
with no constraints on individual proteins within bulk cohorts. The total
available ribosome budget is reported separately, since moving templates
cannot resolve a global ribosome deficit. An impossible template budget raises
an error on projection. Projection and normalization can couple held-out
families, so the resulting scores are not strictly independent forecasts.

## Results and use

The `cohort33-77d43bb0` snapshot contains 28 explicit and five bulk cohorts.
At 6 aa/s and 0.5 active fraction, the ENCODE focused prior violates nine
cohort limits and the global prior violates four. Projection removes these
violations at the assumed ceiling while conserving 580,000 templates. At
11 aa/s and 0.5 active, the global prior has no violations and the focused
prior has seven. Total occupied ribosomes are 2.832 million at 6 aa/s and
1.545 million at 11 aa/s versus 3.328 million assumed available.

The global ENCODE spot median absolute log2 error is 1.041 before projection
and 1.045 after at 6 aa/s and 0.5 active, compared with 0.683 for the
unscaled, unprojected held-out forecast. Global aggregation and normalization
change the spot scale. The Guo frozen length observation model has centered
median absolute log2 error 0.772 and Spearman 0.794 for both at displayed
precision. Footprints are relative assay observations and cannot establish
absolute flux or speed. Uniform-speed occupancy depends on fixed protein
flux and therefore does not change with template allocation.

All Battich, Arango, Park and Guo results were previously exposed. Scores
are exploratory. Scoring uses positive matched observations, with separate
explicit and global supports. The global gene values for scoring are a
proportional lift of cohort totals, not independently inferred gene fluxes.
No claim of gene-level capacity is made for the bulk groups.

From the checkout

```sh
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.template_estimate freeze
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.template_estimate score
```

The first command rebuilds frozen features from the existing source outputs.
The second writes a snapshot keyed by the cohort names. Repeating it with
the same names replaces that snapshot. Context records the names and feature
checksum. Call `estimate_templates(program, method="n_encode_fit",
scope="focused", speed_aa_s=6, active_fraction=0.5)` for the optional
projected vector. Set `project=False` for the unmodified prior and its
violations. Defaults for speed and active fractions come from the supplied
program. A feasible program is needed to construct the input.

The extended program snapshot is `cohort41-ca6a4a14`, with 36 explicit and
five bulk cohorts. It uses the program's MDH1 and GLUD1 active-fraction
overrides, as recorded in its context. At 6 aa/s the focused ENCODE prior
violates 11 limits and the global prior violates five. At 11 aa/s these
counts are eight and zero. The global 6 aa/s projection increases SLC25A5
from about 288 to 302 templates, reducing its assumed active packing from
1.039 to 0.99. The remaining changes and spot/footprint scores are in the
snapshot tables. Reproduce this snapshot with

```sh
PYTHONPATH=src:. ../sc03/.venv/bin/python -B -m calibration.hela.template_estimate score extended
```

The `program` active-fraction rows use each cohort's own assumed active
fraction. Other rows apply a single uniform fraction to every cohort.
