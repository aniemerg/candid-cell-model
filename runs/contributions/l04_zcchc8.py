"""Q6NZY4, PMID 35688157. Human NEXT resolves as a dimer of
heterotrimers. Preserve the per-protomer accounting of l04_zfc3h1.
Assume assembly of an RBM7 unit with one ZCCHC8 precedes MTR4
capture in this supplemental cohort. Leave background pair delivery,
loss and NEXT retirement with their existing owners.

Compare extra ZCCHC8 at 0 and 0.2 U with matched RBM7, MTR4 and
short RNA for NEXT docking versus PAXT supply. One of each subunit
enters per pair, following the pair through assembled and RNA-bound
states. No change in cleavage specificity or oligomeric cooperativity.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_zfc3h1 as targeting
from runs.nuclear_inventory import cell, nucleus


class Rbm7Capture(targeting.Mtr4Assembly):
    source = "Use the first input for the scaffold. Assume stable capture in 1 T at 0.2 U RBM7."


zcchc8 = cell.stock(nucleus, "free_zcchc8", U)
rbm7 = cell.stock(nucleus, "free_rbm7", U)
parts: tuple[Component, ...] = (
    Rbm7Capture(helicase=zcchc8, partner=rbm7, adaptor=targeting.pair, capture=5 / (U * T)),
)
start: dict[Stock, Quantity] = {zcchc8: 0 * U, rbm7: 0 * U}
