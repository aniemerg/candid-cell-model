"""Q9UDW1, R-HSA-9866164 and R-HSA-9866291. Reserve UQCR10
after CYC1 and before BCS1L positions the Rieske subunit.
The completion set tracks available partners per CYTB. The
existing preformed sets bypass this explicit assembly route.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l02_bcs1l import remaining
from runs.contributions.l03_cyc1 import before_ten
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l03_uqcc6 import FinalSubunit
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Uqcr10Reservation(FinalSubunit):
    source = (
        "Assume prompt insertion after TOM passage and one UQCR10 "
        "per CIII protomer. Borrow UQCR11 joining slope 0.5/(U T)."
    )


message, engaged, precursor, bound = (
    cell.stock(cytosol, "uqcr10_" + label, U) for label in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted = cell.stock(matrix, "inserted_uqcr10", U)
# PMID 29449567 row 5249. Mean hepatocyte half-life 180.023
# and 180.576 h at local 10 min/T as proxy for unpaired chains.
loss = 0.693147 / (180.2995 * 6 * T)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_uqcr10"),
    TomTransit(pore=free, cargo=precursor, engaged=bound, delivered=inserted).named("uqcr10_passage"),
    Uqcr10Reservation(precursor=before_ten, subunit=inserted, product=remaining),
    Access(pool=inserted).named("uqcr10_insertion_access"),
    degradation(inserted, loss, source="Borrow total protein lifetime for free UQCR10."),
)
# At matched holo-CYC1 vary UQCR10 and compare loaded BCS1L.
# Each completion through this branch retains one heme c1 and one UQCR10.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, precursor, bound, inserted)}
