"""Surface delivery permits laminin-211 to bridge DAG1 and nidogen-1.

R-HSA-9913336 is the existing l02_sspn delivery. PMID 27526028
visualizes calcium-mediated binding of laminin alpha2 LG4 to a
matriglycan repeat. Assume adequate extracellular calcium and a
single accessible matrix contact per delivered pair. Since nidogen
binds gamma1 (PMID 7781764), allow either order of assembly and
retain its binding kinetics in the doubly bound state. Ignore avidity.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l02_sspn import surface
from runs.contributions.l05_laminin211 import outside, retained
from runs.contributions.l12_laminin111 import nidogen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixBridge(Component):
    source = (
        "Borrow the l05_laminin211 1/(U T) and 0.1/T association and "
        "release scales for both contacts to isolate partner supply. "
        "Permit two unit association demands before proportional sharing."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    bridged: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    receptor_access = share(receptor, capacity=ceiling * receptor, grant=proportional)
    ligand_access = share(ligand, capacity=ceiling * ligand, grant=proportional)
    retained_access = share(retained, capacity=ceiling * retained, grant=proportional)
    docked_access = share(docked, capacity=ceiling * docked, grant=proportional)
    bridge_access = share(bridged, capacity=ceiling * bridged, grant=proportional)
    dock = cycle(rate=association * receptor * ligand,
                 per_cycle=[move(1, ligand, docked), spend(1, receptor)])
    undock = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, ligand), form(1, receptor)])
    anchor = cycle(rate=association * receptor * retained,
                   per_cycle=[move(1, retained, bridged), spend(1, receptor)])
    detach = cycle(rate=release * bridged,
                   per_cycle=[move(1, bridged, retained), form(1, receptor)])
    link = cycle(rate=association * linker * docked,
                 per_cycle=[move(1, docked, bridged), spend(1, linker)])
    unlink = cycle(rate=release * bridged,
                   per_cycle=[move(1, bridged, docked), form(1, linker)])


docked = cell.stock(cytosol, "sarcolemma_dag1_laminin211", U)
bridged = cell.stock(cytosol, "sarcolemma_dag1_laminin211_nidogen", U)
bridge = MatrixBridge(receptor=surface, ligand=outside, linker=nidogen, retained=retained,
                      docked=docked, bridged=bridged)
parts: tuple[Component, ...] = (bridge,)
# Compare unoccupied delivered complexes with or without LAMA2 supply
# at matched beta1 and gamma1. Count docked and bridged with each
# DAG1 pair and laminin trimer, and bridged with all bound nidogen.
start: dict[Stock, Quantity] = {docked: 0 * U, bridged: 0 * U}
