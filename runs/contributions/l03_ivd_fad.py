"""R-HSA-70730 IVD tetramer with FAD. Couple flavin loading to matrix FAD.

Reactome complex R-HSA-70730 in R-HSA-70895: four IVD P26440 chains,
each with one FAD, mitochondrial matrix. PMID 9214289 (human enzyme
crystal structure): a homotetramer with one noncovalent FAD per
subunit beside the acyl-CoA site. l08_ivd already runs isovaleryl-CoA
oxidation on FAD-loaded sites and passes the electrons to ETF. Its
one supply of loaded sites absorbed flavin loading, so IVD never
drew on FAD.

Here a separate cohort of newly imported apo sites takes one FAD
each from the matrix pool that SLC25A32 fills, and only then joins
the active sites. That pool is shared with SDHA flavinylation, ETF,
ETFDH, FDXR, D2HGDH and PRODH2, so loading IVD competes with them
and low FAD delays leucine catabolism from this cohort and its
draw on oxidized ETF. The FAD is retained through turnover and
leaves with the enzyme at the existing l08_ivd loss. Sites are
counted singly, as in l08_ivd. Tetramer closure is not rate
limiting here and FAD-dependent folding is not resolved.

The background supply of loaded sites in l08_ivd is kept, as for
the D2HGDH, ETFDH, FDXR and PRODH2 cohorts, so the default cell is
unchanged. The apo cohort starts empty. Mathieson PMID 29449567
Data 2 row 2254, 209.557 and 229.617 h in hepatocytes, is not
applied. Loss stays with l08_ivd. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l08_ivd import active
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class IvdFlavinLoading(EtfdhFad):
    source = (
        "Assumed. One T encounter at unit FAD and unit apo site, the "
        "slope used for ETFDH and FDXR. One oxidized flavin retained "
        "per site. No measured loading rate."
    )


apo = cell.stock(matrix, "apo_ivd_site", U)
parts: tuple[Component, ...] = (
    IvdFlavinLoading(precursor=apo, flavin=inside, bound=active).named("l03b_ivd_fad_loading"),
)
# Matrix FAD keeps its policy in l03_sdha. Illustrative: supply one U
# of apo sites at fixed isovaleryl-CoA and vary riboflavin input, then
# compare 3-methylcrotonyl-CoA with SDHA flavinylation.
start: dict[Stock, Quantity] = {apo: 0 * U}
