"""Early inhibitory partition of cytosolic PKA by ARHGAP36.

Q6ZRI8. doi:10.1038/ncomms12963 reports direct PKA inhibition and
later endolysosomal targeting. Select the initial binding interval
before sorting. Use the accessible catalytic alpha pool. No Rho
substrate assigned on inferred family annotation alone.

At matched cAMP and PKIG vary ARHGAP36. Compare PKIG capture
and PKA-dependent PLN marking in a conditional coexpression pulse.
Each contact holds one inhibitor and one kinase equivalent, outside
the available catalytic pool. Retain resting kinase turnover only.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount, spend
from runs.contributions.l03_pkig import active, control
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PkaInhibition(Component):
    source = (
        "Borrow PKIG capture 2/(U T) and release 0.1/T to compare "
        "availability with equal hypothetical kinetic constants."
    )
    kinase: Stock = reads_amount(U)
    blocker: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = cycle(rate=control.capture * kinase * blocker,
                    per_cycle=[move(1, kinase, bound), spend(1, blocker)])
    release = cycle(rate=control.release * bound,
                    per_cycle=[move(1, bound, kinase), form(1, blocker)])


free = cell.stock(cytosol, "available_arhgap36", U)
bound = cell.stock(cytosol, "arhgap36_pka_alpha", U)
parts: tuple[Component, ...] = (PkaInhibition(kinase=active, blocker=free, bound=bound),)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
