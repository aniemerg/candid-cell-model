"""R-HSA-71040 GCDH tetramer with FAD. Couple flavin loading to matrix FAD.

Reactome complex R-HSA-71040 in R-HSA-71064: four GCDH Q92947 chains,
each with one FAD (ChEBI:57692), mitochondrial matrix. PMID 15274622
(human enzyme crystal structures): a homotetramer with one
noncovalent FAD per subunit at the glutaryl-CoA site. l03_gcdh runs
glutaryl-CoA oxidation on FAD-loaded sites and passes the electrons
to ETF. Its one supply of loaded sites absorbed flavin loading, so
GCDH never drew on FAD.

Here a separate cohort of newly imported apo sites takes one FAD
each from the matrix pool that SLC25A32 fills, and only then joins
the active sites, as l03_ivd_fad does for IVD. That pool is shared
with SDHA flavinylation, ETF, ETFDH, FDXR, D2HGDH, PRODH2 and IVD,
so loading GCDH competes with them, and low FAD delays crotonyl-CoA
formation from lysine carbon and this cohort's draw on oxidized ETF.
The FAD is retained through turnover and leaves with the enzyme at
the measured l03_gcdh loss. Sites are counted singly, as in l03_gcdh.
Tetramer closure is not rate limiting here.

Chains that do not take FAD are cleared. Flavin is needed for
acyl-CoA dehydrogenase subunits to reach an assembly-competent fold
in mitochondria (shown for the related medium-chain enzyme, Saijo
and Tanaka 1995, J Biol Chem 270:1899; borrowed across the family,
not shown for GCDH). So an apo cohort met by little FAD is mostly
lost instead of waiting.

The background supply of loaded sites in l03_gcdh is kept, so the
default cell is unchanged. The apo cohort starts empty. Implemented,
not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l03_gcdh import active
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class GcdhFlavinLoading(EtfdhFad):
    source = (
        "Assumed. One T encounter at unit FAD and unit apo site, the "
        "slope used for ETFDH, FDXR and IVD. One oxidized flavin "
        "retained per site. No measured loading rate."
    )


apo = cell.stock(matrix, "apo_gcdh_site", U)
parts: tuple[Component, ...] = (
    GcdhFlavinLoading(precursor=apo, flavin=inside, bound=active).named("l03_gcdh_fad_loading"),
    Access(pool=apo).named("l03_apo_gcdh_site_access"),
    degradation(
        apo, 0.05 / T,
        source=(
            "Assumed 20 T clearance of flavin-free chains, about ninety "
            "times faster than the measured loss of loaded GCDH. No "
            "measured apo half-life."
        ),
    ),
)
# Matrix FAD keeps its policy in l03_sdha. Illustrative: supply one U
# of apo sites at fixed glutaryl-CoA and vary riboflavin input, then
# compare crotonyl-CoA with IVD loading and SDHA flavinylation. At
# unit FAD about 95% of the cohort loads; at 0.05 U FAD half is lost.
start: dict[Stock, Quantity] = {apo: 0 * U}
