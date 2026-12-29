"""DAB2 selects megalin carrying vitamin D binding protein.

In a proximal tubule scenario supply filtered GC-calcidiol through
the existing extracellular handle. Compare LDL capture and GC uptake.
Count selected in all l11_ldl_clasp ready-pit balances plus receptor,
GC and calcidiol. Internal retains GC and calcidiol together.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l11_dab2 import pit
from runs.contributions.l11_gc import bound
from runs.contributions.l11_ldl_clasp import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MegalinCapture(Component):
    source = (
        "Reactome R-HSA-8863472 PMID 12234931 DAB2-megalin, PMC6896899 "
        "human proximal tubule GC-bound calcidiol uptake. One GC per "
        "LRP2, one occupied receptor per DAB2. Assume permissive cubilin "
        "and match LDL clasp capture, release, 2/T access and effective "
        "1 T delivery with rapid uncoating and implicit energy. Assume "
        "stable receptor cohort with 2 T return after ligand separation."
    )
    surface: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    cargo = share(ligand, capacity=limit * ligand, grant=proportional)
    choice = share(occupied, capacity=limit * occupied, grant=proportional)
    exits = share(selected, capacity=limit * selected, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * surface * ligand,
                 per_cycle=[move(1, surface, occupied), spend(1, ligand)])
    detach = cycle(rate=release * occupied, per_cycle=[move(1, occupied, surface), form(1, ligand)])
    select = cycle(rate=binding * ready * occupied,
                   per_cycle=[move(1, occupied, selected), spend(1, ready)], publish_extent=True)
    abort = cycle(rate=release * selected, per_cycle=[move(1, selected, occupied), form(1, ready)])
    uptake = cycle(rate=transit * selected,
                   per_cycle=[move(1, selected, returning), form(1, internal), form(1, coat), form(1, adaptor)],
                   publish_extent=True)
    recycle = flow(source=returning, target=surface, rate=release * returning)


surface, occupied, selected, returning, internal = (
    cell.stock(cytosol, name, U) for name in (
        "apical_lrp2", "lrp2_gc_calcidiol", "dab2_ap2_lrp2_gc_calcidiol",
        "returning_lrp2", "internal_gc_calcidiol",
    )
)
parts: tuple[Component, ...] = (
    MegalinCapture(surface=surface, ligand=bound, occupied=occupied, ready=ready, selected=selected,
                   coat=competent, adaptor=pit, returning=returning, internal=internal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, occupied, selected, returning, internal)}
