"""Q8N668. PMID 37172566 human Commander structural model.
One COMMD1 completes the COMMD1-10 ring with CCDC22/93.
Use Retriever-specific VPS29, VPS35L and VPS26C as a preformed
unit separate from assembled retromer. Add DENND10 to produce
the mobile species used by WASH-dependent endosomal recycling.
This tests scaffold supply without assuming copper occupancy
is necessary for LDLR return.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_commander import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CommanderCompletion(Component):
    source = (
        "One equivalent of each subassembly per complex. Assume "
        "sequential completion with the unit encounter rate of "
        "l08_commander. Use finite stable structural inputs during "
        "this pulse, with no subcomplex recycling inferred."
    )
    commd1: Stock = reads_amount(U)
    kit: Stock = reads_amount(U)
    ccc: Stock = reads_amount(U)
    retriever: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    dennd10: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    close = cycle(rate=association * commd1 * kit,
                  per_cycle=[move(1, commd1, ccc), spend(1, kit)])
    connect = cycle(rate=association * ccc * retriever,
                    per_cycle=[move(1, ccc, joined), spend(1, retriever)])
    complete = cycle(rate=association * joined * dennd10,
                     per_cycle=[move(1, joined, mobile), spend(1, dennd10)], publish_extent=True)


commd1, kit, ccc, retriever, joined, dennd10 = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_commd1", "commd2_to_10_ccdc22_ccdc93_kit", "complete_ccc",
        "available_retriever", "ccc_retriever", "free_dennd10",
    )
)
parts: tuple[Component, ...] = (
    CommanderCompletion(commd1=commd1, kit=kit, ccc=ccc, retriever=retriever,
                        joined=joined, dennd10=dennd10, mobile=mobile),
)
start: dict[Stock, Quantity] = dict.fromkeys(states, 0 * U)
