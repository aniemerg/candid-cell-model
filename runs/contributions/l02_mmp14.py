"""Surface dimer availability limits pericellular collagen I turnover.

R-HSA-1458433 title and supplied catalyst list disagree. Use MMP14
(P50281), supported independently by PMC1679699 for cell surface
collagenolysis, without assigning this reaction to TMPRSS6. Restrict
the optional collagen pulse to matrix within reach of this surface.
One occupied dimer processes one accessible trimer equivalent.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_pcolce2 import collagen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceCollagenase(Component):
    source = (
        "Assume 1 T monomer pairing at unit surface abundance and "
        "2 T dimer residence before capture. Match soluble MMP1 "
        "encounter at equal active units. Lump local triple helix "
        "opening and cutting into 5 T like l02_mmp1. Keep fragments "
        "together as one backbone equivalent without assigning ends. "
        "Catalytic metals and water buffered."
    )
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.2 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    mono_access = share(monomer, capacity=limit * monomer, grant=proportional)
    pair_access = share(dimer, capacity=limit * dimer, grant=proportional)
    pair = cycle(rate=encounter * monomer * monomer / 2,
                 per_cycle=[spend(2, monomer), form(1, dimer)])
    split = cycle(rate=off * dimer, per_cycle=[spend(1, dimer), form(2, monomer)])
    bind = cycle(rate=capture * dimer * substrate,
                 per_cycle=[move(1, substrate, bound), spend(1, dimer)])
    cleave = cycle(rate=activity * bound,
                   per_cycle=[move(1, bound, fragments), form(1, dimer)], publish_extent=True)


monomer, dimer, bound, fragments = states = tuple(
    cell.stock(cytosol, "surface_mmp14_" + label, U)
    for label in ("active_monomer", "active_dimer", "collagen_i_bound", "collagen_i_fragments")
)
route = SurfaceCollagenase(monomer=monomer, dimer=dimer, substrate=collagen,
                           bound=bound, fragments=fragments)
parts: tuple[Component, ...] = (
    route,
    synthesis(monomer, 0 * U / T, source="Pulse of processed surface enzyme."),
    degradation(monomer, 0.05 / T, source="Borrow MMP1 20 T free lifetime including surface clearance."),
)
# At fixed monomer load vary pairing and compare MMP1 fragments and
# DDR1 access. Monomer + 2(dimer + bound) counts enzyme. Add bound
# and fragments to collagen totals, one trimer equivalent each.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
