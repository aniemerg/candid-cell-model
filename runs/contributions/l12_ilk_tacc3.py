"""PMID 18283114: centrosomal ILK supports association of Aurora A
with TACC3/ch-TOG. Compare CKAP5 partition into clathrin bridges
across available ILK at fixed TPX2:AURKA input. One positioned unit
holds one ILK and one naive TACC3. Transfer releases both, with one
phosphate on TACC3 and the same active AURKA retained.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_tacc3 import active, substrate, tacc3, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rsu1 import ilk
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PolePosition(SkaPairing):
    source = (
        "Assume RUVBL1-permissive mitotic poles. Resolve co-residence "
        "as one scaffold opportunity per substrate without requiring "
        "direct contact. Borrow TPX2 association 1/(U T) and 2 T dwell."
    )


class PoleTransfer(Component):
    source = (
        "Test enhanced AURKA access to positioned substrate with an "
        "assumed twofold increase over l01_tacc3 transfer 1/(U² T). "
        "ILK serves only as scaffold. Both substrates use the same "
        "low-occupancy kinase approximation."
    )
    kinase: Stock = reads_amount(U)
    positioned: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    prime = cycle(rate=activity * kinase * positioned * atp, publish_extent=True,
                  per_cycle=[move(1, positioned, marked), form(1, released), move(1, atp, adp)])


held = cell.stock(cytosol, "ilk_positioned_tacc3", U)
parts: tuple[Component, ...] = (
    Access(pool=substrate).named("unmarked_tacc3_access"),
    Access(pool=held).named("positioned_tacc3_access"),
    PolePosition(first=ilk, second=substrate, pair=held),
    PoleTransfer(kinase=active, positioned=held, released=ilk, marked=tacc3, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {held: 0 * U}
