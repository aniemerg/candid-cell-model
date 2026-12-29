"""At fixed NARS1 substrate compare charged Asn capture with and without
competing His delivery. Include bound carriers in both tRNA and eEF1A
totals. Delivery returns one tRNA and GDP-bound factor, releasing phosphate.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l05_his_delivery import HistidineDelivery
from runs.contributions.l06_eef1b import inactive
from runs.contributions.l06_nars1 import charged, free
from runs.contributions.l06_queuine import ready
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AsnDelivery(HistidineDelivery):
    source = (
        "O43776 RHEA:11180 and R-HSA-156908. Use existing NARS1-charged "
        "carrier with no assumed effect of queuine status on eEF1A "
        "binding. Reserve a distinct Asn-limited cohort outside the "
        "generic Q-sensitive pulse. Borrow 2/(U T) binding and delivery, "
        "0.2/T dissociation and 3/T access from l05_his_delivery."
    )


bound = cell.stock(cytosol, "eef1a1_gtp_asn_trna", U)
waiting = cell.stock(cytosol, "asparagine_waiting_80s", U)
delivery = AsnDelivery(bound=bound, waiting=waiting, free=free, charged=charged,
                       loaded=loaded, inactive=inactive, ready=ready, phosphate=phosphate_c)
parts: tuple[Component, ...] = (delivery,)
start: dict[Stock, Quantity] = {bound: 0 * U, waiting: 0 * U}
