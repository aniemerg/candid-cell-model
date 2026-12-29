"""Q9H069. Reactome R-HSA-9993560 and structural model
doi:10.1038/s41467-023-41480-7 Fig 2c. Transfer distal DRC3
linker contact to the human motile cilium as an optional assembly
step. Assume one DRC3 per completed unit, accessible after DRC9/10
recruitment. Order and reversibility are illustrative.

Substitute separate DRC3 and residual sets for l12_drc9.rest.
Count occupied once toward DRC3 and each joint constituent, then
follow assembled units through CCDC39/40 installation. Vary DRC3
at matched joint input and compare free DRC9/10 dimer and retained
repeats. This tracks fully assembled complexes only and leaves
partial-complex motility unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_drc9 import joint
from runs.contributions.l12_ccdc39 import drc
from runs.nuclear_inventory import cell


class DistalLink(Component):
    source = __doc__
    joint: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    # Reuse 1 T capture at unit partners, 2 T residence and 2/T
    # combined exit ceiling from l12_drc9, which shares joint.
    limit = parameter(2 / T, nonnegative=True)
    access = share(occupied, capacity=limit * occupied, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * joint * three,
                    per_cycle=[move(1, joint, occupied), spend(1, three)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, joint), form(1, three)])
    finish = cycle(rate=bind * occupied * rest,
                   per_cycle=[move(1, occupied, complete), spend(1, rest)], publish_extent=True)


three = cell.stock(cilium, "free_drc3", U)
occupied = cell.stock(cilium, "ndrc_backbone_drc9_drc10_drc3", U)
rest = cell.stock(cilium, "ndrc_remaining_without_drc3_drc9_drc10", U)
parts: tuple[Component, ...] = (
    DistalLink(joint=joint, three=three, occupied=occupied, rest=rest, complete=drc),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (three, occupied, rest)}
