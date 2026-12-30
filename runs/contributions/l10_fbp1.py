"""Hepatic FBP1 competes with ALDOA and FBP2 for cytosolic F1,6BP.

Vary PFKFB output at fixed liver enzyme and AMP. Follow MPI entry
versus triose delivery. Each FBP1 hydrolysis leaves one phosphate
on the C6 product and releases the other. Neither inhibitor is spent.
"""
from runs.oligomerization import homomer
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
# FBP1 forms a 4-chain enzyme. Mature FBP1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
fbp1_assembly = homomer(
    "FBP1", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P09467 (FBP1), RHEA:11064. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(fbp1_assembly.chain, 0 * U / T, source="Optional hepatic cohort without basal delivery."),
    degradation(active, 0.1 / T, source="Borrow FBP2 mean active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
parts = (*parts, *fbp1_assembly.parts)
start.update(fbp1_assembly.start)
