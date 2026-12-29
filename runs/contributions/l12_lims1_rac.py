"""PMID 20926685 separates ILK-dependent attachment and PINCH1-RSU1
dependent Rac1 activation during spreading. At equal PINCH1 compare
actin bridges and WAVE engagement as RSU1 rises. Count Rac across
both nucleotide and effector states. Release GDP for each GTP captured.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l12_rsu1 import pair, blocked
from runs.contributions.l12_kalrn import inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SpreadingExchange(Component):
    source = (
        "Use an unresolved adhesion GEF cohort, with no catalytic "
        "assignment to either scaffold. Assume equal signaling by "
        "RSU1:PINCH1 with or without ILK, half recruitment at 1 U "
        "occupied scaffold and dilute GEF. Borrow effective Kalirin "
        "1/(U² T) exchange in the initial linear regime."
    )
    pair: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    rate = parameter(1 / (U * U * T), nonnegative=True)
    _active = enzyme * (pair + masked) / (half + pair + masked)
    activate = cycle(rate=rate * _active * substrate * donor, publish_extent=True,
                     per_cycle=[move(1, substrate, product), move(1, donor, released)])


gef = cell.stock(cytosol, "rsu1_responsive_rac_gef", U)
parts: tuple[Component, ...] = (
    SpreadingExchange(pair=pair, masked=blocked, enzyme=gef, substrate=inactive,
                      product=rac, donor=gtp, released=gdp),
    synthesis(gef, 0 * U / T, source="Conditional recruitable GEF input distinct from parvin-PIX."),
    degradation(gef, 0.1 / T, source="Assume 10 T lifetime as for Kalirin."),
)
start: dict[Stock, Quantity] = {gef: 0 * U}
