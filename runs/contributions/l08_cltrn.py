"""Q9HBJ8. PMC4591816 supports ancillary collectrin dependence
of B0AT1. For SIT1 use human coexpression evidence in l08_sit1_pro.
Assign one CLTRN per competent unit. Exclude human B0AT3 and
separate transport from partner assembly. Count collectrin in
each cargo, surface complex and retired unit as well as free.

Vary collectrin allocation between transporter precursors in
a short proximal-tubule delivery pulse. Compare uptake in separate
substrate windows. l08_b0at1 uses distinct filtrate Na while the
SIT1 bath uses shared extracellular salts. Do not combine them into
one filtrate balance. Each tryptophan to WARS1 brings one Na.
Each proline to EPRS1 brings two Na and one chloride.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l08_b0at1 import active
from runs.contributions.l08_sit1_pro import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollectrinAllocation(Component):
    source = (
        "Assume 1 T binding per unit accessible partner with no "
        "pre-insertion losses. Match B0AT1 insertion to the existing "
        "1/T SIT1 delivery. No independent collectrin permeation. "
        "Set preassembled transporter inputs aside for this contrast."
    )
    partner: Stock = reads_amount(U)
    neutral: Stock = reads_amount(U)
    imino: Stock = reads_amount(U)
    neutral_pair: Stock = reads_amount(U)
    imino_pair: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    pair_neutral = cycle(rate=capture * partner * neutral,
                         per_cycle=[move(1, neutral, neutral_pair), spend(1, partner)],
                         publish_extent=True)
    pair_imino = cycle(rate=capture * partner * imino,
                       per_cycle=[move(1, imino, imino_pair), spend(1, partner)],
                       publish_extent=True)
    insert = flow(source=neutral_pair, target=surface, rate=transit * neutral_pair, publish_total=True)


partner, neutral, imino, pair = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "renal_collectrin", "unpaired_slc6a19", "unpaired_slc6a20", "apical_bound_b0at1_collectrin",
    )
)
parts: tuple[Component, ...] = (
    CollectrinAllocation(partner=partner, neutral=neutral, imino=imino, neutral_pair=pair,
                         imino_pair=cargo, surface=active),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
