"""Q15884. PMID 34927784, human mammary epithelial localization,
ITCH association and ENTREP ubiquitination. Select ENTREP1 itself
as substrate of bound ITCH. Shared enzyme competes with ARRDC1
for inactive NOTCH1 sorting. Keep modified ENTREP1 on the endosome
for this pulse. No terminal fate assigned to the modified adaptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_arrdc1 import itch, donor, HectTransfer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EntrepContact(InhibitorBinding):
    source = (
        "One membrane ENTREP1 activates one ITCH upon binding. "
        "Assume ARRDC1-like 1/(U T) encounter and 0.5/T escape. "
        "Borrow its two-step HECT route, one donor package per mark."
    )


class EntrepRelease(Component):
    source = "Return one ITCH after transfer with the ARRDC1 1 T release delay."
    marked: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    detach = cycle(rate=release * marked, per_cycle=[move(1, marked, product), form(1, enzyme)],
                   publish_extent=True)


free, bound, intermediate, marked, product = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "endosomal_entrep1", "itch_entrep1", "ub_itch_entrep1", "itch_ub_entrep1", "ub_entrep1",
    )
)
parts: tuple[Component, ...] = (
    EntrepContact(inhibitor=free, partner=itch, bound=bound),
    Access(pool=bound).named("entrep1_itch_access"),
    HectTransfer(substrate=bound, donor=donor, intermediate=intermediate, product=marked).named("itch_entrep1"),
    EntrepRelease(marked=marked, product=product, enzyme=itch),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
