"""Hepatic FBP1 competes with ALDOA and FBP2 for cytosolic F1,6BP.

Vary PFKFB output at fixed liver enzyme and AMP. Follow MPI entry
versus triose delivery. Each FBP1 hydrolysis leaves one phosphate
on the C6 product and releases the other. Neither inhibitor is spent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pfkfb4 import f26bp
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_fbp2 import fbp, f6p
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LiverHydrolysis(Component):
    source = (
        "P09467 RHEA:11064. Use annotated substrate Km 2.7 micromolar "
        "(PMID 17350621 muscle-focused comparison) as a proxy at local "
        "10 micromolar/U. PMID 12674499 distinguishes human liver and "
        "muscle AMP sensitivity. Assume 1 U liver AMP midpoint, tenfold "
        "the l10_fbp2 free muscle scale. Model F2,6BP competition with "
        "assumed 0.1 U Ki, rapid anomer exchange, buffered Mg and water "
        "and 0.5/T maximum per active site, matching unit FBP2 flux."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    _capacity = turnover * enzyme * (1 * U) / (1 * U + amp)
    _km = 0.27 * U + 2.7 * regulator
    hydrolyze = cycle(rate=_capacity * substrate / (_km + substrate),
                      per_cycle=[move(1, substrate, sugar), form(1, phosphate)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_fbp1_sites", U)
reaction = LiverHydrolysis(enzyme=active, substrate=fbp, sugar=f6p,
                           phosphate=phosphate_c, regulator=f26bp, amp=amp)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional hepatic cohort without basal delivery."),
    degradation(active, 0.1 / T, source="Borrow FBP2 mean active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
