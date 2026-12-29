"""Q96DC9. PMID 30472188 reports poly-SUMO-dependent YAP
recognition and deubiquitination. Transfer substrate handling
alone to an optional cytosolic cohort. Compare EIF3H competition
and PDLIM7 access at matched tagged input. Count held once each
in YAP, ubiquitin package and modified OTUB2 inventories. No
linkage assignment based on isolated chain cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_eif3h import tagged, yap, material
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OtubContact(Usp21Capture):
    source = (
        "Assume one competent poly-SUMO OTUB2 binds one accessible "
        "tagged YAP. Borrow USP21 encounter 1/(U T) and off 0.5/T."
    )


class OtubHydrolysis(Usp21Hydrolysis):
    source = (
        "Use USP21 cleavage 1/T with buffered water. Assume removal "
        "of one whole ubiquitin package as for EIF3H, reuse modified "
        "enzyme and leave SUMO chain length unresolved."
    )


active = cell.stock(cytosol, "polysumo_otub2", U)
held = cell.stock(cytosol, "polysumo_otub2_tagged_yap", U)
parts: tuple[Component, ...] = (
    OtubContact(inhibitor=active, partner=tagged, bound=held),
    OtubHydrolysis(occupied=held, enzyme=active, site=yap, returned=material),
    Access(pool=active).named("active_otub2_access"),
    Access(pool=held).named("otub2_yap_access"),
    synthesis(active, 0 * U / T, source="Optional premodified DUB delivery."),
    degradation(active, 0.1 / T, source="Assume free lifetime 10 T as for EIF3H."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}
