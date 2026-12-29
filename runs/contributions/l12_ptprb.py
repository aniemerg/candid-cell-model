"""P23467 RHEA:10684, PMID 26642851. Endothelial VE-PTP
associates with Tie2 and limits its signaling. Resolve one exposed
phosphate in the l06_tek tail cohort. Treat that site as PTPRB
accessible before p85 binding and after p85 departure. Site specificity
and protection during binding are assumptions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_tek import phosphorylated, stimulated
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tie2Reset(Component):
    source = (
        "Assume stimulation persists after hydrolysis. Match l06_tek "
        "phosphorylation at unit ATP and phosphatase, with 1 U tail "
        "half-scale and 2/T maximum turnover. Share free phosphotails "
        "at up to 4/T including p85 capture. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    access = share(tail, capacity=limit * tail, grant=proportional)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(2 / T, nonnegative=True)
    clear = cycle(rate=turnover * enzyme * tail / (half + tail),
                  per_cycle=[move(1, tail, receptor), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "surface_active_ptprb", U)
reaction = Tie2Reset(enzyme=enzyme, tail=phosphorylated, receptor=stimulated, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0 * U / T, source="Optional endothelial surface pulse."),
    degradation(enzyme, 0.05 / T, source="Borrow PTPRM mean surface lifetime."),
)
# Stimulated + phosphorylated + docked is fixed. Each reset returns one Pi.
start: dict[Stock, Quantity] = {enzyme: 0 * U}
