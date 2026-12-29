"""GP-P16219-0033539. ACADS tetramer with FAD. Couple loading to matrix FAD.

PMID 3597357 (Finocchiaro 1987, abstract read; short chain, medium
chain and isovaleryl-CoA dehydrogenases purified from human liver):
each is a homotetramer and spectra and other evidence indicated one
mole of FAD per subunit. The SCAD product from butyryl-CoA was
identified as crotonyl-CoA, which l03_acads already forms.

l03_acads runs butyryl-CoA oxidation on FAD-loaded ACADS sites and
its one supply of loaded sites absorbed flavin loading, so ACADS
never drew on FAD. Here a separate cohort of newly imported apo sites
takes one FAD each from the matrix pool SLC25A32 fills, then joins the
active sites, as l03_ivd_fad does for IVD and l03_gcdh_fad for GCDH.
That pool is shared with SDHA flavinylation, ETF, ETFDH, FDXR, D2HGDH,
PRODH2, IVD and GCDH, so loading ACADS competes with them, and low FAD
delays the last turn of short-chain oxidation from this cohort, the
crotonyl-CoA that ECHS1 and HADH take on, and this cohort's draw on
oxidized ETF.

Chains that take no FAD are cleared, as for GCDH: flavin is needed for
acyl-CoA dehydrogenase subunits to fold into an assembly-competent
form in mitochondria (shown for the medium-chain enzyme, Saijo and
Tanaka 1995, J Biol Chem 270:1899; borrowed across the family, not
shown for ACADS). Sites are counted singly, as in l03_acads, and
tetramer closure is not resolved. The FAD is retained through turnover
and leaves with the enzyme at the measured l03_acads loss. The
background supply of loaded sites in l03_acads is kept, so the default
cell is unchanged, and the apo cohort starts empty. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_acads import active
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AcadsFlavinLoading(EtfdhFad):
    source = (
        "Assumed. One T encounter at unit FAD and unit apo site, the "
        "slope used for ETFDH, FDXR, IVD and GCDH. One oxidized flavin "
        "retained per site. No measured loading rate."
    )


apo = cell.stock(matrix, "apo_acads_site", U)
parts: tuple[Component, ...] = (
    AcadsFlavinLoading(precursor=apo, flavin=inside, bound=active).named("l03_acads_fad_loading"),
    Access(pool=apo).named("l03_apo_acads_site_access"),
    degradation(
        apo, 0.05 / T,
        source=(
            "Assumed 20 T clearance of flavin-free chains, about sixty "
            "times faster than the measured loss of loaded ACADS. No "
            "measured apo half-life."
        ),
    ),
)
# Matrix FAD keeps its policy in l03_sdha and loaded sites theirs in
# l03_acads. Illustrative: supply one U of apo sites at fixed butyryl-CoA
# and vary riboflavin input, then compare crotonyl-CoA with IVD and GCDH
# loading. At unit FAD about 95% of the cohort loads.
start: dict[Stock, Quantity] = {apo: 0 * U}
