"""Q9BPZ3 and PMID 16772376. Tethered PABP experiments support
translation inhibition by competition with eIF4G even when PABP
remains attached. Resolve that route on the existing open CP message
with eIF4E and PABP already present. The message choice is illustrative.
Do not additionally remove PABP from the tail in this scenario.

A bound PAIP2 leaves no accessible PABP bridge for loop closure.
Count this state in total CP message and PAIP2. Binding does not
consume a new eIF4E or interrupt scanning. Assume one effective
inhibitor footprint, sharing the template allocation already used
for 4E-BP1 and closure. Borrow 2/(U T) capture and 0.5/T release from
cap partners. Hold inhibitor total fixed over the short pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_cp_loop import message
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PAIP2Competition(CapPartner):
    source = __doc__


free = cell.stock(cytosol, "free_paip2", U)
bound = cell.stock(cytosol, "cp_mrna_pabp_paip2", U)
parts: tuple[Component, ...] = (PAIP2Competition(cap=message, partner=free, occupied=bound),)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
