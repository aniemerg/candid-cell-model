"""Reactome 99 R-HSA-9993549 and linked N-DRC events, line 642.
doi:10.1038/s41467-023-41480-7 supports a DRC1/2/4 backbone. Transfer
the scaffold logic to human motile cilia. Use the existing GAS8-positive
N-DRC pool and downstream CCDC39/40 repeat vacancies.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_ccdc39 import drc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NexinTransport(Component):
    source = (
        "Assume 1 T effective entry of preassembled DRC1:DRC2 with "
        "permissive IFT. Use one GAS8 (DRC4) allotment and one set "
        "of remaining subunits per scaffold, leaving oligomerization "
        "unresolved. Match 1/T unit-partner assembly in l12_ccdc39."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    gas8: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=outside, target=inside, rate=transit * outside, publish_total=True)
    assemble = cycle(rate=capture * inside * gas8,
                     per_cycle=[move(1, inside, scaffold), spend(1, gas8)])
    finish = cycle(rate=capture * scaffold * partners,
                   per_cycle=[move(1, scaffold, complete), spend(1, partners)], publish_extent=True)


outside = cell.stock(cytosol, "drc1_drc2", U)
inside, gas8, scaffold, partners = (
    cell.stock(cilium, name, U) for name in (
        "drc1_drc2", "free_gas8", "drc1_drc2_gas8", "ndrc_peripheral_sets",
    )
)
transport = NexinTransport(outside=outside, inside=inside, gas8=gas8,
                           scaffold=scaffold, partners=partners, complete=drc)
parts: tuple[Component, ...] = (transport,)
# Use separate partners instead of preloaded drc. Include drc, drc_first
# and installed in DRC1:DRC2 totals together with both free and scaffold states.
start: dict[Stock, Quantity] = {s: 0 * U for s in (outside, inside, gas8, scaffold, partners)}
