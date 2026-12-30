# Detected HeLa N-glycosylation sites

[`sites.csv`](sites.csv) gives the number of distinct detected Asn positions for 41 frozen HeLa protein accessions. Turiák et al. used intact glycopeptide nanoLC–MS/MS and validation against deglycosylated peptides on a commercial Pierce HeLa protein digest. The extraction uses only the authors' human glycopeptide Table S2. Bovine and human/bovine-ambiguous assignments from the separate tables are excluded. [Turiák et al. 2019](https://doi.org/10.1038/s41598-019-51428-x), [human glycopeptides, Supplementary Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC6794373.1/41598_2019_51428_MOESM3_ESM.xlsx)

The S2 workbook contains 69 reports across 42 protein labels. LAMP1 Asn249 occurs twice, leaving 68 unique protein and position pairs. The paper's prose counts 69 sites across 43 proteins. The extraction follows the workbook and counts each position once, regardless of peptide or glycoform multiplicity. The same study's Table S1 records the UniProt accession and reference protein length for each S2 label. The join requires a unique S1 identity, exact accession in the HeLa abundance and turnover inputs, and matching frozen chain length. The only excluded identity was HLA-C P30508, which has one site and lacks a frozen accession. This leaves 67 sites in the CSV. [Protein identifiers, Supplementary Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6794373.1/41598_2019_51428_MOESM2_ESM.xlsx), [frozen HeLa abundance](../../../frozen/abundance/copies.csv.gz)

## Transfer estimate

For accession `i`, let `n_i` be the detected site count, `s_i` the synthesis rate in chains per cell per hour and `L_i` the chain length in residues. With assumed occupancy `q` at the detected sites, the coverage-limited transfer per synthesized residue is `q × sum(s_i × n_i) / sum(s_i × L_i)`. The denominator includes all assigned chains synthesized on cytosolic ribosomes, including ER-associated ribosomes, and excludes mitochondrial-genome translation.

The frozen rates give **1.78 × 10⁻⁵ detected sites per synthesized assigned cytosolic residue** at `q = 1`, or 9.79 × 10⁵ sites per cell per hour divided by 5.48 × 10¹⁰ residues per cell per hour. Adding the frozen model's assumed unassigned residue demand to the denominator gives 1.60 × 10⁻⁵ under the same numerator assumption. For an ER-transfer sensitivity, omitting the reported ANXA3 site, whose ER access is unresolved, gives 1.72 × 10⁻⁵ on the assigned denominator. [Frozen synthesis fluxes](../../../frozen/turnover/maintenance.csv.gz), [unassigned cytosolic synthesis estimate](../../../data/codon_use/README.md), [ANXA3 cytosolic annotation](https://reactome.org/content/detail/R-HSA-5333033)

Detection establishes that a site was observed with a glycan in this sample. Glycopeptide signal shares describe the glycoforms among detected signals and cannot estimate the fraction of synthesized chains that get glycosylated at that site. Missed proteins and sites and unknown occupancy act in opposite directions on the full-occupancy estimate. A nonzero lower bound on the total transfer rate would require an independently supported occupancy floor at the detected sites. Use actual chain synthesis rates when applying the conditional estimate to a changing culture.

## Rebuild

The two source workbooks are from Turiák et al. 2019 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived CSV joins the authors' detected human sites to frozen HeLa accessions and counts unique positions. The rebuild uses Python's standard library and writes aggregate counts only. [Open-access article and license](https://pmc.ncbi.nlm.nih.gov/articles/PMC6794373/)

```sh
python3 -B calibration/hela/human_gem/genome_data/glycans/rebuild.py \
  --s1 /path/to/41598_2019_51428_MOESM2_ESM.xlsx \
  --s2 /path/to/41598_2019_51428_MOESM3_ESM.xlsx
```

| File | SHA-256 |
| --- | --- |
| Supplementary Table S1 | `e5c1e0f09ee84e0f9b791346577cfbc4a2844478330b73d605bfcc1e0ec7a55b` |
| Supplementary Table S2 | `a764fa81d0f40bfb815519e31d11a8fe3a2637a3489b651b33f866b0c824eb56` |
| Generated site counts | `74a348d7832bc4ad9379d552de5a8b1b20b0210036343c5999764d881352dd03` |
