"""Compare cytosolic PPA1 and LHPP extents at matched ATP and PPi.

The three tail states sum to a fixed input RNA cohort. Count one
new AMP on the first product and two on the second. Each incorporation
releases one shared PPi, worth two Pi upon hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicTailExtension(Component):
    source = (
        "Q9NRJ5 RHEA:11332. PMID 27647534 mouse round spermatids "
        "support PAPOLB extension of selected poly(A) tails. Assume "
        "compatible human TBPL1 mRNA, cytosolic fraction only. Stop "
        "after two additions without inferring final length or altered "
        "translation. Assume equal competing ends at 1 U half-response, "
        "1/T saturated activity per enzyme at unit ATP and buffered Mg."
    )
    enzyme: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    _hazard = transfer * enzyme * atp / (1 * U + initial + first)
    add_one = cycle(rate=_hazard * initial,
                    per_cycle=[move(1, initial, first), spend(1, atp), form(1, ppi)], publish_extent=True)
    add_two = cycle(rate=_hazard * first,
                    per_cycle=[move(1, first, second), spend(1, atp), form(1, ppi)], publish_extent=True)


active, initial, first, second = (
    cell.stock(cytosol, name, U) for name in
    ("active_papolb", "tbpl1_tail_initial", "tbpl1_tail_plus_one", "tbpl1_tail_plus_two")
)
parts: tuple[Component, ...] = (
    CytosolicTailExtension(enzyme=active, initial=initial, first=first, second=second,
                           atp=atp_c, ppi=ppi),
    synthesis(active, 0 * U / T, source="Optional germ cell enzyme pulse."),
    degradation(active, 0.1 / T, source="Borrow illustrative PAPOLA 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, initial, first, second)}
