"""Resolve the neogenin-sensitive increment of HJV coreceptor activity.

Q92859, PMC4933279 supports a facilitating HJV-neogenin interaction
in mouse liver. Blood 111:5195 (2008) reports BMP2 utilization and
neogenin-independent activity in cultured cells. Keep the existing
unassisted binding route. Interpret competent surface units as ALK3
and ActRIIA containing in this optional hepatic comparison. Model
surface proximity as an additional encounter route with rapid release
of the organizer. Do not infer an obligatory intermediate.

Vary available neogenin at fixed HJV, BMP2 and SOSTDC1. Compare
SMAD1 transfer and trapped BMP2. Count paired once in both coreceptor
balances. Existing receptor states retain all bound ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_sostdc1 import bmp2, free, bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HJVPresentation(Component):
    source = (
        "Assume one NEO1 per competent HJV unit. Borrow BMP2 capture "
        "and 1 T residence. Assume an extra basal encounter rate at "
        "1 U paired and two available receptor uses per T. Fixed "
        "surface cohorts before recycling. SOSTDC1 allocates ligand."
    )
    neo: Stock = reads_amount(U)
    hjv: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(receptor, capacity=limit * receptor, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * neo * hjv, per_cycle=[move(1, neo, paired), spend(1, hjv)])
    detach = cycle(rate=off * paired, per_cycle=[move(1, paired, neo), form(1, hjv)])
    aid = cycle(rate=encounter * paired * ligand * receptor,
                per_cycle=[move(1, receptor, engaged), spend(1, ligand)], publish_extent=True)


neo = cell.stock(cytosol, "surface_neo1", U)
hjv = cell.stock(cytosol, "surface_hjv", U)
paired = cell.stock(cytosol, "surface_neo1_hjv", U)
parts: tuple[Component, ...] = (
    HJVPresentation(neo=neo, hjv=hjv, paired=paired, ligand=bmp2, receptor=free, engaged=bound),
)
start: dict[Stock, Quantity] = {neo: 0 * U, hjv: 0 * U, paired: 0 * U}
