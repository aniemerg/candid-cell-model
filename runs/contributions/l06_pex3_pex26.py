"""P56589. PMID 23460677 mammalian PEX19-PEX26 targeting
through PEX3. Resolve the additional PEX3 supplied by PEX16,
leaving the distinct background sites in l02_pex19 unchanged.
For a finite-site-only comparison set l02_pex19 route transit
to zero. Compare PEX5 recovery and class I cargo insertion with
equal PEX26 message and varying PEX3. Count one PEX3, PEX19 and
PEX26 per docked unit. Only insertion restores both partners.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_pex19 import loaded, free, delivered
from runs.contributions.l08_pex3_release import pex3, peroxisome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class TailDelivery(Component):
    source = (
        "PMID 23460677 direct carrier-dependent pathway. Borrow "
        "l08_pmp_dock 1/(U T) docking, l02_pex19 1/T insertion "
        "and rapid carrier release. No TRC40 nucleotide charge. "
        "Only free additional receptor sites engage loaded carriers."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * receptor * cargo,
                 per_cycle=[move(1, cargo, held), spend(1, receptor)])
    release = cycle(rate=insertion * held,
                    per_cycle=[move(1, held, anchor), form(1, receptor), form(1, returned)],
                    publish_extent=True)


held = cell.stock(peroxisome, "membrane_pex3_pex19_pex26", U)
parts: tuple[Component, ...] = (
    TailDelivery(receptor=pex3, cargo=loaded, held=held, returned=free, anchor=delivered),
    Access(pool=pex3).named("membrane_pex3_access"),
    Access(pool=loaded).named("pex26_on_pex19_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
