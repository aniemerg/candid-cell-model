"""R-HSA-6784228 PRODH2:FAD. Couple flavin loading to matrix FAD.

Reactome complex R-HSA-6784228 in R-HSA-389661: PRODH2 Q9UF12 with
FAD, inner membrane, matrix face. PMID 25697095 (recombinant human
enzyme): a flavoenzyme that oxidizes trans-4-hydroxy-L-proline and
passes the electrons to a quinone. l01_prodh2 already runs that
reaction on holoenzyme and feeds QH2 to complex III. Its one supply
of holoenzyme absorbed flavin loading, so PRODH2 never drew on FAD.

Here a separate cohort of newly imported apoenzyme takes one FAD
from the matrix pool that SLC25A32 fills, and only then joins the
active holoenzyme. That pool is shared with SDHA flavinylation, ETF,
ETFDH, FDXR and D2HGDH, so loading PRODH2 competes with them and
low FAD delays hydroxyproline oxidation from this cohort. The FAD
is retained through turnover and leaves with the enzyme at the
existing l01_prodh2 loss. Noncovalent binding and no release on
the pulse timescale are assumed.

The background holoenzyme supply in l01_prodh2 is kept, as for the
D2HGDH, ETFDH and FDXR cohorts, so the default cell is unchanged.
The apo cohort starts empty. Niu PMID 35579278 EV2 Tab3 row 9839:
5.89e5 PRODH2 copies per hepatocyte, one FAD each at full loading,
not mapped to U. Mathieson PMID 29449567 Data 2 row 7303, 72.599
and 91.367 h, is not applied. Loss stays with l01_prodh2.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_prodh2 import active
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l03_slc25a32 import inside
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Prodh2Flavinylation(EtfdhFad):
    source = (
        "Assumed. One T encounter at unit FAD and unit apoenzyme, the "
        "slope used for ETFDH and FDXR. One oxidized flavin retained "
        "per chain. No measured loading rate."
    )


apo = cell.stock(matrix, "inner_membrane_apo_prodh2", U)
parts: tuple[Component, ...] = (
    Prodh2Flavinylation(precursor=apo, flavin=inside, bound=active).named("l03b_prodh2_fad_loading"),
)
# Matrix FAD keeps its policy in l03_sdha. Illustrative: supply one U
# of apoenzyme at fixed hydroxyproline and vary riboflavin input, then
# compare QH2 from PRODH2 with SDHA flavinylation.
start: dict[Stock, Quantity] = {apo: 0 * U}
