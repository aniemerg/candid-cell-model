"""Reactome 99 R-HSA-9993549 and linked N-DRC events, line 642.
doi:10.1038/s41467-023-41480-7 supports a DRC1/2/4 backbone. Transfer
the scaffold logic to human motile cilia. Use the existing GAS8-positive
N-DRC pool and downstream CCDC39/40 repeat vacancies.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_dnah7 import InnerArmDelivery, motor, slots, atp_c, adp_c, phosphate_c
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_ccdc39 import drc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NexinEntry(InnerArmDelivery):
    source = (
        "R-HSA-9993549. Assume DRC1:DRC2 travels as one cargo, using "
        "shared KIF3 and an IFT slot. Borrow DNAH7 loading and transit "
        "at 1 T each at unit inputs and one ATP budget per journey."
    )


class NexinTransport(Component):
    source = (
        "PMID 23354437 and UniProt Q8IXS2 support coassembly. Assume "
        "one DRC2 per DRC1 before entry. Use one GAS8 (DRC4) allotment "
        "and one set of remaining subunits per scaffold, leaving oligomerization "
        "unresolved. Match 1/T unit-partner assembly in l12_ccdc39."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    gas8: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=capture * first * second,
                 per_cycle=[move(1, first, outside), spend(1, second)], publish_extent=True)
    assemble = cycle(rate=capture * inside * gas8,
                     per_cycle=[move(1, inside, scaffold), spend(1, gas8)])
    finish = cycle(rate=capture * scaffold * partners,
                   per_cycle=[move(1, scaffold, complete), spend(1, partners)], publish_extent=True)


first = cell.stock(cytosol, "free_drc1", U)
second = cell.stock(cytosol, "free_drc2", U)
loaded = cell.stock(cilium, "drc1_drc2_on_ift", U)
outside = cell.stock(cytosol, "drc1_drc2", U)
inside, gas8, scaffold, partners = (
    cell.stock(cilium, name, U) for name in (
        "drc1_drc2", "free_gas8", "drc1_drc2_gas8", "ndrc_peripheral_sets",
    )
)
transport = NexinTransport(first=first, second=second, outside=outside, inside=inside, gas8=gas8,
                           scaffold=scaffold, partners=partners, complete=drc)
parts: tuple[Component, ...] = (transport, NexinEntry(cargo=outside, kinesin=motor, slot=slots,
    loaded=loaded, delivered=inside, atp=atp_c, adp=adp_c, pi=phosphate_c))
# Use separate partners instead of preloaded drc. Include drc, drc_first
# and installed in DRC1:DRC2 totals together with free, train and scaffold states.
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, second, loaded, outside, inside, gas8, scaffold, partners)}
