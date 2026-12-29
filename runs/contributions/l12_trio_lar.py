"""Compare WAVE2 engagement across surface LAR at fixed dilute TRIO.
Count RAC1-GDP plus GTP and effector-bound forms. One exchanged GTP
remains on Rac until the existing hydrolysis step. No second reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_ptprf import lar
from runs.contributions.l12_kalrn import inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrioExchange(Component):
    source = (
        "PMID 8643598, LAR cytoplasmic domain interaction and isolated "
        "TRIO GEF-D1 Rac exchange. Test a localization-limited fraction "
        "of active TRIO with rapid equilibrium on excess PTPRF tails. "
        "Assume 1 U half recruitment, independent phosphatase activity "
        "and negligible depletion of receptors. Borrow Kalirin exchange "
        "at 1/(U^2 T) in the low-substrate regime. Omit GEF-D2."
    )
    enzyme: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    _local = enzyme * anchor / (half + anchor)
    load = cycle(rate=exchange * _local * substrate * donor,
                 per_cycle=[move(1, substrate, product), move(1, donor, released)], publish_extent=True)


enzyme = cell.stock(cytosol, "lar_recruitable_trio_gef", U)
parts: tuple[Component, ...] = (
    TrioExchange(enzyme=enzyme, anchor=lar, substrate=inactive, product=rac, donor=gtp, released=gdp),
    synthesis(enzyme, 0 * U / T, source="Optional mature TRIO input with accessible D1."),
    degradation(enzyme, 0.1 / T, source="Borrow Kalirin 10 T effective lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
