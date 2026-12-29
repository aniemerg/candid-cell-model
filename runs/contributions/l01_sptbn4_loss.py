"""Q9H254. Bound CaMKII marks beta-IV spectrin for faster turnover.

PMID 34153319 reports S2254-dependent loss using human constructs,
mouse fibroblasts and human cardiac tissue. Transfer this susceptibility
conditionally to the l01_sptbn4 disc cohort. Resolve phosphorylation
of the scaffold by its tethered kinase. Return the kinase on commitment
to loss and use the shared retirement boundary for exposed spectrin.
Protease and fragment fate unresolved. No hours to T conversion.

At fixed CaMKII compare PLB marking and late sodium entry with and
without scaffold marking. Count unbound, kinase-bound, committed and
both cumulative retired amounts toward the scaffold. One phosphate
remains per committed or subsequently retired marked spectrin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_sptbn4 import site, bound, free, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class DiscMarking(Component):
    source = (
        "Assume 1/T transfer per occupied site, ATP midpoint 1 U. "
        "Each site represents one susceptible beta chain. Assume "
        "irreversible release into a degradation-prone fraction."
    )
    occupied: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    commit = cycle(rate=turnover * occupied * atp / (1 * U + atp),
                   per_cycle=[move(1, occupied, marked), form(1, kinase), move(1, atp, adp)],
                   publish_extent=True)


marked = cell.stock(cytosol, "sptbn4_ps2254_committed", U)
parts: tuple[Component, ...] = (
    DiscMarking(occupied=bound, kinase=free, marked=marked, atp=atp_c, adp=adp_c),
    Access(pool=bound).named("disc_camk2d_access"),
    Access(pool=site).named("disc_sptbn4_access"),
    degradation(site, 0.05 / T, source="Assume slow 20 T exposed scaffold lifetime."),
    degradation(marked, 0.5 / T, source="Assume 2 T marked lifetime to isolate accelerated loss."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
