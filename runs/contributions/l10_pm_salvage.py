"""Compare an optional free pyridoxamine pulse to preformed PMP.
Both can supply PNPO ammonium and PLP for ALT1, but the free vitamer
costs one ATP first. PHOSPHO2 can then release pyridoxal and Pi.
Count the B6 ring across all four forms and bound PLP. This
ATP-coupled route replaces the unsupported free-substrate shortcut
suggested by MAR04070. No additional PNPO activity is introduced.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_pnpo import pmp
from runs.contributions.l09_phospho2 import kinase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PyridoxamineSalvage(Component):
    source = (
        "Human pyridoxal kinase O00764 PMID 15249053 supports ATP "
        "phosphorylation of pyridoxamine. Q9NVS9 accepts phosphorylated "
        "PMP. Borrow the l09_phospho2 dilute unit-input rate assuming "
        "low vitamer occupancy, available Mg and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=activity * enzyme * vitamin * atp,
        per_cycle=[move(1, vitamin, ester), move(1, atp, adp)], publish_extent=True,
    )


pm = cell.stock(cytosol, "pyridoxamine", U)
route = PyridoxamineSalvage(enzyme=kinase, vitamin=pm, ester=pmp, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {pm: 0 * U}
