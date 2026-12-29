"""Free BUB3 can enter either the BUB1 template route or BUBR1:MCC.
Count one BUBR1 in partners, checkpoint and held APC/C. For de novo
assembly leave the preassembled partners input at zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_mad2l1 import partners
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_znf207 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BubR1Assembly(Component):
    source = (
        "O60566 PMID 27030009 human cells and purified BUB3:BUBR1 binding "
        "support direct association and MCC participation. Borrow BUB1 "
        "capture rate and stable 1:1 assembly from l12_znf207 for the "
        "mitotic interval. No kinase activity required for this binding."
    )
    bub3: Stock = reads_amount(U)
    bubr1: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=binding * bub3 * bubr1,
                 per_cycle=[move(1, bubr1, pair), spend(1, bub3)], publish_extent=True)


bubr1 = cell.stock(cytosol, "mitotic_free_bubr1", U)
parts: tuple[Component, ...] = (
    synthesis(bubr1, 0 * U/T, source="Optional mitotic BUBR1 delivery."),
    degradation(bubr1, 0.05/T, source="Assume same free lifetime as BuGZ, 20 T."),
    Access(pool=bubr1).named("bubr1_access"),
    BubR1Assembly(bub3=free, bubr1=bubr1, pair=partners),
)
start: dict[Stock, Quantity] = {bubr1: 0 * U}
