"""R-HSA-73534 DHODH:FMN. Couple flavin loading to cytosolic FMN.

Reactome complex R-HSA-73534 in R-HSA-500753: DHODH Q02127 with one
FMN, inner membrane, catalytic domain facing the intermembrane space.
PMID 10889450 (human enzyme structure) shows the bound FMN beside
the orotate site, with the quinone tunnel leading to it. l05_cad
already lets holoenzyme oxidize dihydroorotate and reduce Q. Its one
supply of holoenzyme absorbed flavin loading, so DHODH never drew on
FMN.

Here a separate cohort of newly inserted apoenzyme takes one FMN
from the cytosolic pool that riboflavin kinase fills and only then
joins the active enzyme. The intermembrane space is taken as open
to that pool through the outer membrane. FLAD1 draws the same FMN
to make FAD for the matrix, and BLVRB and IYD use it too, so
loading DHODH competes with them and low riboflavin delays orotate
formation from this cohort. FMN is retained through turnover and
leaves with the enzyme at the existing l05_cad loss.

The background holoenzyme supply in l05_cad is kept, as for the
PRODH2, D2HGDH, ETFDH and FDXR cohorts, so the default cell is
unchanged. The apo cohort starts empty. Niu PMID 35579278 EV2 Tab3
row 5126: 2.59e5 DHODH copies per hepatocyte, one FMN each at full
loading, not mapped to U. Mathieson PMID 29449567 Data 2 row 1223,
306.63 and 201.71 h, is not applied. Loss stays with l05_cad.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l05_cad import dhodh
from runs.contributions.l08_riboflavin import fmn
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DhodhFlavinLoading(EtfdhFad):
    source = (
        "Assumed. One T encounter at unit FMN and unit apoenzyme, the "
        "slope used for FAD loading of ETFDH and FDXR. One oxidized "
        "FMN retained per chain. No measured loading rate."
    )


apo = cell.stock(matrix, "inner_membrane_apo_dhodh", U)
parts: tuple[Component, ...] = (
    DhodhFlavinLoading(precursor=apo, flavin=fmn, bound=dhodh).named("l03b_dhodh_fmn_loading"),
)
# Cytosolic FMN keeps its owner's policy. Membrane pools are indexed
# by matrix as in l05_cad. Illustrative: supply one U of apoenzyme at
# fixed dihydroorotate and vary riboflavin input, then compare orotate
# with matrix FAD delivered through FLAD1 and SLC25A32.
start: dict[Stock, Quantity] = {apo: 0 * U}
