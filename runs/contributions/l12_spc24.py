"""Q8NBT2. PMID 28012276, human reconstitution. Two direct
NDC80 complexes bind mitotically phosphorylated CENP-T in addition
to MIS12-linked NDC80. Count only the direct slots on the presented
l07_cenpm scaffold, retaining its buffered phosphorylation convention.
Use the SPC24-SPC25 ends of intact tetramers from l01_nuf2 and keep
the preassembled MIS12 modules accounted for by l07_cenpm separate.

Compare free MIS12 loading at matched extra tetramer input with
different presentations. Include single and double in scaffold totals
and one and two additional copies of each chain respectively. No
change in MIS12 counts on existing scaffolds. Follow one mitosis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_nuf2 import tetramer
from runs.contributions.l07_cenpm import presented
from runs.contributions.l07_mis18 import renewal
from runs.nuclear_inventory import cell, nucleus


class DirectDocking(Component):
    source = __doc__
    available: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    # Assume identical independent sites and stable occupancy.
    # Match MIS12 association at 1/T per site with 1 U tetramer,
    # allowing three concurrent unit-site demands including MIS12.
    limit = parameter(3 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=2 * bind * available * bare * renewal.mitotic,
                  per_cycle=[move(1, bare, single), spend(1, available)], publish_extent=True)
    second = cycle(rate=bind * available * single * renewal.mitotic,
                   per_cycle=[move(1, single, double), spend(1, available)], publish_extent=True)


single = cell.stock(nucleus, "cenpm_direct_ndc80_single", U)
double = cell.stock(nucleus, "cenpm_direct_ndc80_double", U)
parts: tuple[Component, ...] = (
    DirectDocking(available=tetramer, bare=presented, single=single, double=double),
)
start: dict[Stock, Quantity] = {single: 0 * U, double: 0 * U}
