"""Q8N5K1. PMID 20010695 supports NAF-1 dependence of BCL2
antagonism of Beclin at the ER. PMID 19580816 motivates a
cluster-loaded CISD2 input. No iron consumption or transfer
assigned to recruitment. Compare ULK1 priming and PI3P production
at fixed BCL2 while varying holo-CISD2. Use a closed pulse because
hepatocyte half-lives in hours do not set a T scale.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_beclin import BeclinRetention, site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ERScaffold(BeclinRetention):
    source = (
        "One effective holo-CISD2 unit per ER BCL2 docking site. "
        "Borrow reversible 1/(U T) binding and 2 T residence from "
        "the AMBRA1 route. Stoichiometry per oligomer unresolved."
    )


class ERBeclinRetention(BeclinRetention):
    source = (
        "Assume recognition of the unprimed ATG14-associated cohort "
        "and exclusion from both AMBRA1 capture and ULK1 until "
        "release. Match AMBRA1 encounter and residence scales."
    )


cisd2, bcl2, pair, held = (
    cell.stock(cytosol, name, U) for name in (
        "er_holo_cisd2_units", "er_bcl2_sites", "er_cisd2_bcl2", "er_cisd2_bcl2_beclin_atg14",
    )
)
# Include pair and held in both ER partner totals. Held also contains
# one initiation complex and competes with dynein-associated AMBRA1.
parts: tuple[Component, ...] = (
    ERScaffold(anchor=cisd2, complex_pool=bcl2, tethered=pair),
    ERBeclinRetention(anchor=pair, complex_pool=site, tethered=held),
    Access(pool=pair).named("cisd2_bcl2_access"),
    # Spontaneous release here and DAPK1 release in l09_atf6_dapk1 both draw on it.
    Access(pool=held).named("l09_bcl2_beclin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cisd2, bcl2, pair, held)}
