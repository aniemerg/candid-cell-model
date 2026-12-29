"""Q9BZ67. PMID 19572019 reports Bili association with LRP6 and
reduced Axin recruitment in HEK293T cells. Restrict this hypothesis
to a Bili-positive membrane pulse. Compare recruited Axin at fixed
CDK14 and ligand. Count one Bili, one occupied Wnt complex and both
receptor phosphates in held. Independent iRhom pools unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cdk14 import double
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BiliOccupancy(InhibitorBinding):
    source = (
        "Assume transient exclusion of other readers and withdrawal "
        "during association with dual phosphorylated LRP6. One effective "
        "site per complex without requiring direct contact. Match CDK14 "
        "module rates of 1/(U T) binding and 0.5/T release."
    )


free = cell.stock(cytosol, "surface_frmd8", U)
held = cell.stock(cytosol, "frmd8_wnt_lrp6_dual", U)
parts: tuple[Component, ...] = (
    BiliOccupancy(inhibitor=free, partner=double, bound=held),
    Access(pool=free).named("surface_frmd8_access"),
    synthesis(free, 0 * U / T, source="Optional Wnt-associated membrane cohort."),
    degradation(free, 0.1 / T, source="Borrow CDK14 10 T lifetime for free Bili."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
