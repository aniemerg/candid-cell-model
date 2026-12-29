"""R-HSA-5226904. Finite phospho-IRBIT inhibits ITPR1 opening.

PMIDs 11904675, 16754674 support displacement by IP3 and competition
at a common site. Use l05_itpr1's IP3 pool and four-site convention.
Resolve a first inhibitory contact on a closed tetramer with at least
one vacant site. A single contact prevents full occupancy. Maintain
the sparse-channel approximation, ignoring IP3 depletion by binding.

Supply already competent phospho-AHCYL1:NAD+ units with tightly held
cofactor. No NAD redox or exchange, no phosphorylation cycle. Compare
store release and ERp44 occupancy across IP3 pulses at fixed inhibitor.
Blocked holds four channel subunits and one cofactor-loaded inhibitor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_itpr1 import closed, channel, ip3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IrbitBlock(Component):
    source = (
        "Assume 1/(U T) capture per available tetramer. Borrow rapid "
        "independent-site occupancy from l05_itpr1 and 1 T residence "
        "from channel closing. IP3 reduces rebinding upon dissociation."
    )
    inhibitor: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    occupancy = ligand / (ligand + channel.midpoint)
    vacancy = 1 - occupancy * occupancy * occupancy * occupancy
    bind = cycle(rate=association * inhibitor * tetramer * vacancy,
                 per_cycle=[move(1, tetramer, blocked), spend(1, inhibitor)])
    release = cycle(rate=dissociation * blocked,
                    per_cycle=[move(1, blocked, tetramer), form(1, inhibitor)])


free = cell.stock(cytosol, "phospho_ahcyl1_nad", U)
held = cell.stock(cytosol, "phospho_ahcyl1_nad_itpr1", U)
parts: tuple[Component, ...] = (
    IrbitBlock(inhibitor=free, tetramer=closed, blocked=held, ligand=ip3),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
