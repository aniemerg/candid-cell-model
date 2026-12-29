"""O15123, PMC2663314, human endothelial cell signaling.
Ang2 is a weak agonist alone and competes with Ang1. Resolve
initial binding and commitment to a stimulated assembly. Use
surface-accessible ligand oligomer equivalents, one per receptor
set, with valency and clustering folded into commitment. As in
l06_tek, cytosol indexes the surface interface. No uptake.
Retain ligand on activation for this pulse, including after
PTPRB resets a phosphotyrosine. Per ligand count free, bound
and cumulative commitment. Receptors continue through the common
Tie2, phospho and PI3K-bound states. No second kinase activity.

Compare early p85 docking with and without Ang1 as Ang2 supply
varies. Assume identical association and release, 2/(U T) and
0.5/T as for Tie2 docking. Assign Ang2 one fifth of the Ang1
commitment rate (1/T, matching unit-ATP tail phosphorylation).
Only direction transferred, not physical dose response.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_tek import stimulated
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Tie2Occupancy(Component):
    source = __doc__
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    on = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on * ligand * receptor,
                 per_cycle=[move(1, receptor, bound), spend(1, ligand)])
    detach = cycle(rate=off * bound,
                   per_cycle=[move(1, bound, receptor), form(1, ligand)])
    commit = flow(source=bound, target=active, rate=activation * bound, publish_total=True)


receptor, ang1, ang2, first, second = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "unoccupied_endothelial_tek", "outside_angpt1_sets", "outside_angpt2_sets",
        "angpt1_tek", "angpt2_tek",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=receptor, ceiling=4 / T).named("angiopoietin_tek_access"),
    Access(pool=first).named("angpt1_tek_access"),
    Access(pool=second).named("angpt2_tek_access"),
    Tie2Occupancy(ligand=ang1, receptor=receptor, bound=first, active=stimulated).named("angpt1_capture"),
    Tie2Occupancy(ligand=ang2, receptor=receptor, bound=second, active=stimulated,
                  activation=0.2 / T).named("angpt2_capture"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
