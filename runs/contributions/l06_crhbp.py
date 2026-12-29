"""P24387. At matched extracellular UCN1 and UCN2 vary CRHBP
and compare CRHR2 occupancy and Gs turnover. Follow UCN1 through
free, carrier-bound, receptor-bound, internal and deposited states.
For a carrier-only comparison omit CRH or use the CRHR1-free limit
with low free CRH relative to its CRHR2 midpoint. No hormone clearance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ucn import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HormoneBuffer(Component):
    source = (
        "PMID 8836534 human brain competition, UniProt P55089 "
        "receptor exclusion. PMID 10448894 radioligand dissociation "
        "half-times 131 min UCN and 64 min CRH. Borrow only the "
        "off-rate ratio. Assume 0.1/T CRH escape, matching on-rates "
        "0.5/(U T) as for CRHR2 given similar measured association "
        "times. Closed pulse of secreted sites, one hormone per site."
    )
    free: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=capture * free * hormone, per_cycle=[move(1, free, held), spend(1, hormone)])
    escape = cycle(rate=release * held, per_cycle=[move(1, held, free), form(1, hormone)],
                   publish_extent=True)


free, crh, bound, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_crhbp", "outside_crh", "crhbp_crh", "crhbp_ucn1",
))
parts: tuple[Component, ...] = (
    HormoneBuffer(free=free, hormone=crh, held=bound).named("crh_buffer"),
    HormoneBuffer(free=free, hormone=ligand, held=loaded, release=0.1 * 64 / 131 / T).named("ucn1_buffer"),
    Access(pool=free).named("external_crhbp_access"),
    Access(pool=ligand).named("outside_ucn1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
