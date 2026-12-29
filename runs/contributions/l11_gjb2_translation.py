"""Optional GJB2 message pulse feeds both ERGIC assembly routes.
At fixed Cx32 compare neighboring cAMP with competing Sec61 demand.
Count one ribosome in each nascent or translocating chain, one site
only in the latter, and six GJB2 per pure or three per mixed connexon.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_srpsec61 import site
from runs.contributions.l11_ergic_connexin import beta2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConnexinInsertion(Component):
    source = (
        "R-HSA-1629787. PMID 11985493 Cx26 cell-free microsomal "
        "cotranslational integration. Select conventional ER route "
        "only. Assume rapid targeting, one Sec61 for the four-pass "
        "chain through completion and rapid folding without signal "
        "excision. Borrow shared translation initiation and completion "
        "and Sec61 unit handoff. Amino acids and energy implicit, "
        "committed chains finish after template loss."
    )
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    initiate = flow(source=free, target=nascent, rate=loading * message * free)
    insert = cycle(rate=docking * nascent * channel,
                   per_cycle=[move(1, nascent, occupied), spend(1, channel)])
    finish = cycle(rate=completion * occupied,
                   per_cycle=[move(1, occupied, folded), form(1, channel), form(1, free)], publish_extent=True)


message, inactive, nascent, occupied = states = tuple(
    cell.stock(cytosol, name, U) for name in ("gjb2_mrna", "inactive_gjb2_mrna", "nascent_gjb2", "sec61_gjb2")
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("gjb2_decay"),
    ConnexinInsertion(message=message, free=tr.free, nascent=nascent, channel=site,
                      occupied=occupied, folded=beta2[0]),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
