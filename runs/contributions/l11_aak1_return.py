"""AAK1 rebinding delays the PP2A-dependent recovery of AP2.
Count occupied as one marked AP2, one membrane unit and one kinase.
At fixed Rab5 compare free AP2 and new EPN3 marking as GAPVD1 rises.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_aak1 import kinase
from runs.contributions.l11_gapvd1 import coated, gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KinaseDisplacement(Component):
    source = (
        "R-HSA-8871193. PMC2575790 hRME-6 and AAK1 compete for "
        "alpha-adaptin. Permit AAK1 rebinding after scission while "
        "mu2 remains phosphorylated. Assume GAPVD1 accelerates release "
        "by transient contact without committed capture. Rab5 capture "
        "then uses the free patch. Borrow GAPVD1 unit encounter and "
        "2 T spontaneous residence, cap kinase capture and loss at "
        "two pools/T. No further ATP use on already marked AP2."
    )
    kinase: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(kinase, capacity=ceiling * kinase, grant=proportional)
    bind = cycle(rate=encounter * kinase * patch, per_cycle=[move(1, patch, occupied), spend(1, kinase)])
    leave = cycle(rate=(escape + encounter * competitor) * occupied,
                  per_cycle=[move(1, occupied, patch), form(1, kinase)], publish_extent=True)


occupied = cell.stock(cytosol, "aak1_pt156_ap2_vesicles", U)
parts: tuple[Component, ...] = (
    KinaseDisplacement(kinase=kinase, patch=coated, occupied=occupied, competitor=gef),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
