"""Reactome 99 R-HSA-8865774, doi:10.1038/s41589-024-01599-0.
Microtubule structural and kinetic work shows stimulation of TTLL6
by neighboring beta-tail glutamylation. Resolve the first extension
of a primed alpha site. Approximate neighborhood by random mixing
of the fixed 0.25 U cohorts. Assume equal contributions by mono- and di-Glu beta sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ttll7 import marked as beta, glutamate
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_agbl1 import diglu
from runs.contributions.l12_ttll1 import marked as alpha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaExtension(Component):
    source = (
        "Assume half the TTLL1 reference hazard without neighboring marks, "
        "rising to parity at 0.25 U beta marks. Scale gain if lattice size "
        "changes. Retain two-Glu chains during the pulse. Share mono-Glu "
        "sites with CCP5 up to two turnovers per T."
    )
    enzyme: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    neighbor: Stock = reads_amount(U)
    longer: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(primer, capacity=limit * primer, grant=proportional)
    gain = parameter(4 / U, nonnegative=True)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    extend = cycle(rate=activity * enzyme * primer * glu * atp * (1 + gain * (neighbor + longer)),
                   per_cycle=[move(1, primer, extended), spend(1, glu), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


enzyme = cell.stock(cytosol, "active_ttll6", U)
extended = cell.stock(cytosol, "alpha_tubulin_branch_diglu", U)
reaction = AlphaExtension(enzyme=enzyme, primer=alpha, neighbor=beta, longer=diglu, extended=extended,
                          glu=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0.05 * U / T, source="Assume active supply maintains 1 U."),
    degradation(enzyme, 0.05 / T, source="Borrow TTLL1 turnover."),
)
# Count extended once in alpha sites and twice in incorporated Glu.
start: dict[Stock, Quantity] = {enzyme: 1 * U, extended: 0 * U}
