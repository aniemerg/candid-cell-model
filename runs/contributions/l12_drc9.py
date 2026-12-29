"""Reactome R-HSA-9993710 and doi:10.1038/s41467-023-41480-7.
Transfer the structural DRC9-DRC10 coiled-coil contact with DRC1/2
to the human axoneme. Resolve one dimer before completion, leaving
calmodulin regulation unknown. Use split subunits in place of the
preassembled peripheral sets for this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_drc1 import scaffold
from runs.contributions.l12_ccdc39 import drc
from runs.nuclear_inventory import cell


class NexinLinker(Component):
    source = (
        "Assume 1:1 pairing of ciliary subunits, one dimer per scaffold "
        "and peripheral complement capture after docking. Borrow unit-input "
        "1 T assembly times from l12_drc1 and 2 T escape before locking. "
        "The remaining set excludes DRC1, DRC2, GAS8, DRC9 and DRC10."
    )
    nine: Stock = reads_amount(U)
    ten: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(backbone, capacity=limit * backbone, grant=proportional)
    exits = share(joint, capacity=limit * joint, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * nine * ten,
                     per_cycle=[move(1, nine, pair), spend(1, ten)])
    dock = cycle(rate=association * backbone * pair,
                 per_cycle=[move(1, backbone, joint), spend(1, pair)])
    undock = cycle(rate=off * joint, per_cycle=[move(1, joint, backbone), form(1, pair)])
    finish = cycle(rate=association * rest * joint,
                   per_cycle=[move(1, joint, complete), spend(1, rest)], publish_extent=True)


nine, ten, pair, joint, rest = (
    cell.stock(cilium, name, U) for name in (
        "free_drc9", "free_drc10", "drc9_drc10", "ndrc_backbone_drc9_drc10",
        "ndrc_remaining_without_drc9_drc10",
    )
)
parts: tuple[Component, ...] = (
    NexinLinker(nine=nine, ten=ten, pair=pair, backbone=scaffold, joint=joint, rest=rest, complete=drc),
)
# At matched DRC10 vary DRC9 and follow CCDC39 repeat installation.
# Count each dimer in pair, joint and downstream complete complexes.
start: dict[Stock, Quantity] = {s: 0 * U for s in (nine, ten, pair, joint, rest)}
