"""Q9Y5J7 782713 and 782719-21. PMID 14726512 mammalian carrier
import supports membrane-associated TIM9/10 complexes. Assume SLC25A20
uses this family route. Index intermembrane-facing states by the existing
matrix-associated inner membrane system. Represent chaperone capacity
in client slots, leaving exact complex occupancy unresolved. Pool TIM22
processing and insertion with permissive membrane potential.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import carrier
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class TIMCarrierDelivery(Component):
    source = (
        "Q9Y5J7. Assume one T each for capture at unit free slots and "
        "insertion. Conserve slots over this short pulse and neglect "
        "precursor loss. Slow capture delays replacement rather than "
        "removing pre-existing competent carriers."
    )
    free: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * free * client,
                 per_cycle=[spend(1, free), spend(1, client), form(1, held)])
    deliver = cycle(rate=insertion * held, per_cycle=[spend(1, held), form(1, free), form(1, inserted)],
                    publish_extent=True)


slots = cell.stock(matrix, "timm9_timm10_client_slots", U)
precursor = cell.stock(matrix, "ims_slc25a20_precursor", U)
bound = cell.stock(matrix, "tim_bound_slc25a20", U)
route = TIMCarrierDelivery(free=slots, client=precursor, held=bound, inserted=carrier)
supply = synthesis(precursor, 0.05 * U / T, source="Prior replacement scale now covers translation and TOM transit.")
parts: tuple[Component, ...] = (route, supply)
# Synthetic steady throughflow 0.05 U/T matches mature loss at 1 U.
start: dict[Stock, Quantity] = {slots: 1 * U, precursor: 0.05 * U, bound: 0.05 * U}
