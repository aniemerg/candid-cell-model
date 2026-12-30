# Published human enzyme-turnover assignments

`ecmodel_assignments.csv.gz` contains 28,890 enzyme–reaction assignments extracted from the published **ecHumanGEM_v1.5.0** model. Of these, 21,285 pass conservative transfer checks against our pinned Human-GEM v2.2.0, covering 4,610 reactions and 2,138 genes/UniProt accessions. Counts describe data coverage, not exercised biology. No fitting or model simulation was performed.

These are **borrowed model parameters**, not independent measured human in-cell turnover rates. The original assay reference, substrate-matching tier, EC wildcard depth, pH, temperature, mutant status and measurement uncertainty are absent from the MAT. An empty field means unknown, not zero. The associated publication says ecHumanGEM used human kinetic entries without cross-species borrowing, but that statement cannot independently verify each MAT row's experimental provenance.

The focused [glycan rate investigation](glycan_rates.md) traces a repeated low assignment to a hamster DPM record with a total-membrane-protein normalization problem and provides independent human ALG2 kinetics. This demonstrates why transfer eligibility is not kinetic validation.

## Sources and attribution

The transformed table is derived from **SysBioChalmers/ecModels contributors**, [ecHumanGEM MAT](https://github.com/SysBioChalmers/ecModels/blob/d0e2ebf0c440e81f777b069fd52af037e006ea3d/ecHumanGEM/model/ecHumanGEM.mat), commit `d0e2ebf0c440e81f777b069fd52af037e006ea3d` (2022-07-01), and **Human-GEM contributors**, v2.2.0 commit `142eb12c093b8c713967de3b3699e7a6d9196f13`. Both repositories declare [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): [ecModels license](https://github.com/SysBioChalmers/ecModels/blob/d0e2ebf0c440e81f777b069fd52af037e006ea3d/LICENSE.md), [Human-GEM license](https://github.com/SysBioChalmers/Human-GEM/blob/142eb12c093b8c713967de3b3699e7a6d9196f13/LICENSE.md). Changes are extraction, identifier mapping, unit conversion and eligibility classification. The repositories disclaim warranties. No BRENDA dump, `max_KCAT`, `max_SA`, protein sequence database or sequence is redistributed here.

Cite [Domenzain et al., Nature Communications 2022](https://doi.org/10.1038/s41467-022-31421-1) and [Robinson et al., Science Signaling 2020](https://doi.org/10.1126/scisignal.aaz1482). The former describes hierarchical EC/substrate matching and specific-activity-derived turnover; broad matching does not establish that a particular human isozyme was measured. Its published table reports 3,224 enzymes and 88.86% enzyme coverage in the older network, rather than coverage of our pinned model.

Human1's HeLa comparison concerned gene essentiality. Its enzyme-constrained exchange/growth comparison used 11 NCI-60 lines. It does not validate a HeLa-wide active enzyme fraction.

## Reading the table

One row is one negative enzyme coefficient in one expanded source reaction. Raw source column/enzyme-row indices are zero-based. Group rows by `source_reaction` to retain enzyme complexes; they are jointly required, not additive alternatives. Multiple expanded source reactions can be isozyme alternatives. The source's complex construction uses one copy of each participating subunit; the table does not supply measured complex stoichiometry, oligomeric active fraction or localization.

GECKO 2 uses enzyme coefficient `a = -1/kcat_h_inv`. We retain `a`, calculate `source_kcat_s_inv = -1/a/3600`, and record the corresponding target value. This is not a degradation coefficient: the enzyme is occupied and retained. [Source conversion code](https://github.com/SysBioChalmers/GECKO/blob/v2.0.2/geckomat/change_model/convertToEnzymeModel.m) and [seconds-to-hours conversion](https://github.com/SysBioChalmers/GECKO/blob/v2.0.2/geckomat/get_enzyme_data/loadBRENDAdata.m).

`transferable` means a unique reaction crosswalk, proportional full metabolic stoichiometry after summing the source's artificial isozyme arm, and an exact source gene conjunction among target GPR alternatives. It is an identity check, not a kinetic validation. `target_direction` gives the sign relative to target stoichiometry; `stoichiometry_scale` is the absolute source/target coefficient ratio. Target turnover is source turnover times that scale. Preserve source variants rather than summing their capacities. Share each enzyme's active amount across every reaction that uses it.

All other statuses remain in the table for source inspection and are excluded from transfer eligibility. Unmapped, changed or missing records are unknown. Some may require biological curation rather than a different numeric default.

## Defaults are assumptions

The source's [parameter file](https://github.com/SysBioChalmers/ecModels/blob/d0e2ebf0c440e81f777b069fd52af037e006ea3d/ecHumanGEM/scripts/getModelParameters.m) specifies average saturation `sigma=0.5`, total protein `0.505717472 g/gDW`, growth `0.020663429 h^-1`, and glucose uptake `0.641339301 mmol/gDW/h`. The last three are NCI-60 averages. `source_parameters.json` preserves their contexts.

Sigma is an assumed average substrate-saturation factor, not a measured fraction of catalytically active HeLa chains. Do not silently multiply it into an already effective local capacity or count the source protein pool in addition to a live shared enzyme pool. The GECKO 2 matching routine returns zero when no match is found, and its builder then omits the enzyme coefficient; that software convention does not establish a biological zero or justify unconstrained catalysis in our model. This transfer table inserts no global kcat or active-fraction fallback.

## Reproduce the extraction

Download only the model and crosswalk artifacts at these pinned paths, using the repositories/revisions above:

- ecModels: `ecHumanGEM/model/ecHumanGEM.mat`
- Human-GEM: `model/Human-GEM.mat`, `model/reactions.tsv`, `model/metabolites.tsv`

The extractor checks all four SHA-256 digests in `summary.json` before reading them. It imports SciPy only for MAT parsing and performs no optimization or simulation.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  ../sc03/.venv/bin/python -B \
  calibration/hela/human_gem/genome_data/turnover/extract_ecmodel.py \
  --ec-mat /private/tmp/ecHumanGEM-d0e2ebf0.mat \
  --human-mat /private/tmp/human-gem-hela.b6Cp5G/Human-GEM.mat \
  --reactions /private/tmp/humangem-reactions-142eb12.tsv \
  --metabolites /private/tmp/humangem-metabolites-142eb12.tsv \
  --output calibration/hela/human_gem/genome_data/turnover
```

No archive submissions or separate source worktrees were used or executed.
