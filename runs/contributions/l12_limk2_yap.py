"""PMID 25849865 links LIMK2 and YAP localization in ciliogenesis.
Test one indirect mechanism at fixed tension. Vary active LIMK2
with cofilin, adhesion ACTN1 and mobile PDLIM7 present. Existing
cofilin turnover changes filament available for PARVB bridges.
Compare nuclear YAP delivery by adhesion Src. Count PDLIM7 across
mobile, positioned and YAP-bound, preserving the bridge inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_parvb_actinin import crosslinked
from runs.contributions.l01_pdlim7 import site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EnigmaPositioning(Component):
    source = (
        "PMID 30404826 force-dependent recruitment through alpha-actinin. "
        "Use actin-crosslinked adhesion dimers as permissive sites in "
        "excess of PDLIM7. Assume unit-input recruitment in 1 T, "
        "2 T residence and protection during YAP occupancy. Enable "
        "exchange for this pulse in place of fixed positioned input. "
        "No direct LIMK2 phosphorylation of YAP inferred."
    )
    bridges: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    exchange = parameter(0, within=(0, 1))
    recruitment = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    arrive = flow(source=mobile, target=local, rate=exchange * recruitment * bridges * mobile,
                  publish_total=True)
    leave = flow(source=local, target=mobile, rate=exchange * release * local)


mobile = cell.stock(cytosol, "mobile_pdlim7", U)
route = EnigmaPositioning(bridges=crosslinked, mobile=mobile, local=site)
parts: tuple[Component, ...] = (route, Access(pool=site).named("adhesion_pdlim7_access"))
start: dict[Stock, Quantity] = {mobile: 0 * U}
