"""Q9Y5J7 782713 and 782719-21. PMID 14726512 mammalian carrier
import supports membrane-associated TIM9/10 complexes. Assume SLC25A20
uses this family route. Index intermembrane-facing states by the existing
matrix-associated inner membrane system. Represent chaperone capacity
in client slots, leaving exact complex occupancy unresolved. R-HSA-1955380
and human structural evidence doi:10.1038/s41594-026-01849-w support
a handoff within the translocase to a membrane-exposed exit groove.
Assume permissive membrane potential.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_bbox1 import carrier
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class TIMCarrierDelivery(Component):
    source = (
        "Q9Y5J7. Assume one T each for capture at unit free slots and "
        "handoff at unit gate, and one T to insert. Conserve slots over this short pulse and neglect "
        "precursor loss. Slow capture delays replacement rather than "
        "removing pre-existing competent carriers."
    )
    free: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    gate: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    passage = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * free * client,
                 per_cycle=[spend(1, free), spend(1, client), form(1, held)])
    handoff = cycle(rate=passage * held * gate,
                    per_cycle=[spend(1, held), spend(1, gate), form(1, free), form(1, engaged)])
    deliver = cycle(rate=insertion * engaged, per_cycle=[spend(1, engaged), form(1, gate), form(1, inserted)],
                    publish_extent=True)


class TIM22Access(Component):
    source = (
        "One effective occupied groove per client. Grant both unit "
        "handoff demands at 1 U each before proportional limitation."
    )
    gate: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(gate, capacity=limit * gate, grant=proportional)


timm22 = cell.stock(matrix, "timm22_free_grooves", U)
engaged = cell.stock(matrix, "timm22_slc25a20", U)
access = TIM22Access(gate=timm22)
slots = cell.stock(matrix, "timm9_timm10_client_slots", U)
precursor = cell.stock(matrix, "ims_slc25a20_precursor", U)
bound = cell.stock(matrix, "tim_bound_slc25a20", U)
route = TIMCarrierDelivery(free=slots, client=precursor, held=bound, gate=timm22,
                           engaged=engaged, inserted=carrier)
# Balances 1 U of inserted carrier at the measured loss of l03_slc25a20,
# 0.693147 / (508.543 h * 6 T/h), about 0.000227/T.
supply = synthesis(
    precursor, 0.693147 / (508.543 * 6 * T) * (1 * U),
    source="Replacement of measured carrier loss. Covers translation and TOM transit.",
)
parts: tuple[Component, ...] = (route, supply, access)
# Reduce available grooves to delay both insertions. Free TIMM22 plus
# both engaged clients is fixed. Start before the first groove transfer.
start: dict[Stock, Quantity] = {
    slots: 1 * U, precursor: 0.000227 * U, bound: 0.000227 * U, timm22: 1 * U, engaged: 0 * U,
}
