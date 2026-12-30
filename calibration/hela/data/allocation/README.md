# HeLa ribosome allocation

The model owns ribosome residence allocation only. Protein synthesis remains
owned by the frozen turnover and abundance budget. For flux J in chains/hour,
length L in residues and speed v in residues/second, mean occupancy is
J × L / (3600 × v). Translation residue demand remains J × L / 3600.

## Sources

Development footprints are the WT HeLa samples of Arango et al. (2018),
[doi:10.1016/j.cell.2018.10.030](https://doi.org/10.1016/j.cell.2018.10.030),
GEO GSE102113. See `data/mrna/README.md` for the transcript mapping and
measurement definitions. Two replicates are averaged. Only uniquely mapped
transcripts with CDS length within 5% of the protein and positive RNA and
footprints enter the fit. Zero footprints are nondetections.

The independent study is Park et al. (2016),
[doi:10.1016/j.molcel.2016.04.007](https://doi.org/10.1016/j.molcel.2016.04.007),
[GSE79664 Count table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE79nnn/GSE79664/suppl/GSE79664_Count.txt.gz).
Only asynchronous HeLa RNA GSM2100594/595 and footprints GSM2100601/602
are extracted. Synchronized samples are omitted. Counts are raw mapped reads
on source RefSeq annotations. The matching requires a unique approved HGNC
symbol or unique historical alias and an ORF within 5% of the protein length.
Source annotation and isoform choices can still differ.

The family folds use the [HGNC complete set](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt).
Named families of 2–100 protein-coding genes are joined into connected
components so overlapping named families stay in one fold. Ungrouped genes
are singleton components. This is a family proxy and may miss paralogs.
The extraction scripts pin SHA-256 checksums for all inputs.

## Model and limits

The frozen `allocation/settings.json` records the training inputs,
forecast hashes, support and default selection rule. The hybrid combines
reference occupancy with the RNA-to-flux ratio raised to a fitted exponent.
The exponent is fitted by robust log regression on Arango footprints.
The hybrid is projected to preserve the reference total occupancy and
3–12 aa/s effective speed bounds. Effective speed is an assumption that
absorbs cross-study discrepancies. It is not a measured elongation speed.
An optional shrunk gene correction uses Arango residuals, with a 50% log
weight and a fourfold bound. The default was selected from family-blocked
development comparisons before Park release.

The model has no absolute RPF calibration. Raw RPF counts reflect total
footprints over a coding sequence, while count per coding length reflects
density. RNA read counts also depend on effective transcript length. The
RNA-only baseline assumes equal density across coding regions and uses
transcript stock × protein length. Park's paired RNA baseline is conditional
on the independent study's RNA. It is not a frozen prediction. Footprints
can reflect pausing, mapping bias, isoforms, nuclease recovery and exclusion
of disomes. They cannot independently identify completed proteins per second.

The illustrative 10-aa packing spacing and 50% active transcript fraction
are uncertain. Optional strict capacity enforcement raises if a fixed flux
cannot fit. Unrepresented genes retain their original protein-owned flux.
The post-release implied-speed diagnostics normalize each share vector to the
same matched reference total. They are conditional feasibility diagnostics,
with no absolute speed or occupancy measured by the studies.

## Reproduction

Run `python extract_families.py hgnc_complete_set.txt` and
`python extract_park.py GSE79664_Count.txt.gz hgnc_complete_set.txt` from
this directory. From the worktree, run
`PYTHONPATH=src:. python -B -m calibration.hela.allocation development`
to create or verify the frozen forecast and generate capacity scenarios.
Run the same module with `release` to score the independent study and
produce diagnostic tables. The forecast is frozen before release.
