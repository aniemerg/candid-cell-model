"""Q14814, PMID 14630949. MEF2D can occupy the GLUT4 MEF2
element but did not reproduce MEF2A's strong cooperative activation
with GEF in the human promoter comparison. Model a MEF2D-dominant
binding unit occupying the available element without cooperative
output. No claim of general repression, negligible basal transcription
or exclusion of active heterodimers in other tissue contexts.

Vary nuclear MEF2D at fixed positive SLC2A4RG and MEF2A. Compare
l07_slc2a4rg.message and its nascent GLUT4 output. Include held in
the promoter and MEF2D balances. No new Pol II weight is reserved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l07_slc2a4rg import site
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AlternativeOccupancy(Component):
    source = __doc__
    available: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    # Match cooperative 1 T recruitment at unit input and 2 T
    # residence to isolate the effect of losing coactivation.
    limit = parameter(2 / T, nonnegative=True)
    partition = share(available, capacity=limit * available, grant=proportional)
    access = share(factor, capacity=limit * factor, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    occupy = cycle(rate=bind * factor * available,
                   per_cycle=[move(1, available, held), spend(1, factor)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, available), form(1, factor)])


factor = cell.stock(nucleus, "available_mef2d_binding_units", U)
held = cell.stock(nucleus, "mef2d_slc2a4_promoter", U)
parts: tuple[Component, ...] = (
    AlternativeOccupancy(available=site, factor=factor, held=held),
    # l02_cdk4_mef2d marks the same free units, a second consumer.
    Access(pool=factor).named("available_mef2d_access"),
    synthesis(factor, 0 * U / T, source="Optional nuclear MEF2D pulse."),
    degradation(factor, 0.05 / T, source="Assume free lifetime ten promoter residences."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}
