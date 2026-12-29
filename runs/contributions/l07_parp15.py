"""Nuclear PARP15 automodification connects NAD turnover to free ADP-ribose.

Q460N3 RHEA:54424, PMID 25043379 and doi:10.1111/febs.70758 Fig 2.
Use a mature human PARP15 dimer with one tracked acidic acceptor.
The modification resides on the enzyme itself. Count the dimer once.
Do not infer a single unique aspartate from acidic-site recognition.
Use the shared human MacroD2 pool for reversal. Protein-linked and
O-acetyl ADP-ribose have distinct chemistry and kinetic assumptions.

Compare 0 vs 0.1 U dimer with the same nuclear NAD and MacroD2.
Follow NAMPT substrate release and NUDT5 consumption of regenerated
linear ADP-ribose. Count free plus modified dimer as total PARP15.
Each automodification spends one NAD. Its ADP-ribose stays on the
dimer until hydrolysis and then joins the exchanging free pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l05_adprm import adpr
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sirt1 import nad, nicotinamide
from runs.contributions.l10_macrod2 import active as macrod2
from runs.nuclear_inventory import cell, nucleus


class ParpSelfTransfer(Component):
    source = (
        "doi:10.1111/febs.70758. Assume one encounter per T at unit NAD "
        "and a dilute MacroD2 hazard of 1/T at unit enzyme. No transfer "
        "of O-acetyl-ADPR Km to protein substrate. Water implicit."
    )
    enzyme: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    eraser: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    auto = cycle(
        rate=activity * enzyme * donor,
        per_cycle=[move(1, enzyme, modified), move(1, donor, released)], publish_extent=True,
    )
    restore = cycle(
        rate=removal * eraser * modified,
        per_cycle=[move(1, modified, enzyme), form(1, product)], publish_extent=True,
    )


dimer = cell.stock(nucleus, "active_parp15_dimer", U)
modified = cell.stock(nucleus, "mar_parp15_dimer", U)
start: dict[Stock, Quantity] = {dimer: 0 * U, modified: 0 * U}
turnover = ParpSelfTransfer(
    enzyme=dimer, modified=modified, donor=nad, released=nicotinamide, eraser=macrod2, product=adpr,
)
parts: tuple[Component, ...] = (
    turnover, RemodelerAccess(pool=dimer).named("parp15_dimer_access"),
    pt.synthesis(dimer, 0 * U / T, source="Optional mature nuclear dimer supply."),
    pt.degradation(dimer, 0.05 / T, source="Assume 20 T free lifetime and protection until editing."),
)
