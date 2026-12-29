"""R-HSA-9929717. Vary nuclear CCNA2-CDK1 residence and compare
FZR1 retained for the later APC switch. Treat the available FZR1
amount as rapidly exchanging before envelope breakdown. For a
sequential comparison supply APC-CDC20 only in the later pulse.
One FZR1 per occupied state, n ATP to ADP for n retained phosphates.
No spontaneous reset or replacement within the marking pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_fzr1 import fzr1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_ccna_export import nuclear
from runs.nuclear_inventory import cell, nucleus


class FzrPhosphorylation(Component):
    source = (
        "PMC4933264 summarizes four cyclin A-CDK sites on human CDH1 "
        "and attenuated APC association. Use Reactome CDK1 assignment "
        "with already active nuclear cyclin A2. Pool site order and "
        "assume equal 1/(U² T) transfer per remaining site, rapid ATP "
        "exchange. Limiting case where only unmarked FZR1 can switch "
        "coactivators. No inference about additional mitotic sites."
    )
    kinase: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    per_site = parameter(1 / (U * U * T), nonnegative=True)
    available = parameter(1, nonnegative=True)
    mark = cycle(rate=available * per_site * kinase * target * atp,
                 per_cycle=[move(1, target, modified), move(1, atp, adp)], publish_extent=True)


states = [fzr1] + [cell.stock(nucleus, f"fzr1_ccna_{n}_marks", U) for n in range(1, 5)]
parts: tuple[Component, ...] = (
    Access(pool=fzr1).named("competent_fzr1_access"),
    *(FzrPhosphorylation(kinase=nuclear, target=states[n], modified=states[n+1],
                         atp=atp_c, adp=adp_c, available=4-n).named(f"ccna_fzr1_step_{n+1}")
      for n in range(4)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states[1:]}
