"""Continue ordinary SARS1 charging through eEF1A and eEF2.

R-HSA-379992 and R-HSA-156908. Reuse l10_psph and l02_trmt44
charging products. Exclude the distinct Sec precursor. Keep used
carriers separate from the unmodified cohort so delivery cannot make
an Um44 site eligible for repeat methylation. Assume no further editing
after the first charging. Allow repeated SARS1 use at its existing rate.

Move an optional Ser-limited 80S cohort from free capacity. Vary PSPH
input at fixed SARS1. Follow serine competing with SHMT1 and eEF2-ready
ribosomes. One delivery returns one carrier, eEF1A-GDP and phosphate
while accounting for one serine incorporated into an existing chain.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_psph as ser
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l05_his_delivery import HistidineDelivery
from runs.contributions.l06_eef1b import inactive
from runs.contributions.l06_queuine import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SerineDelivery(HistidineDelivery):
    source = "Borrow l05_his_delivery 2/(U T) capture and selection, 0.2/T dissociation and 3/T access."


class ReuseSerineCarrier(Component):
    source = "Match l10_psph 2/T charging at unit free serine, active ligase and ATP."
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(2 / (U * U * U * T), nonnegative=True)
    charge = cycle(rate=activity * enzyme * carrier * amino * atp,
                   per_cycle=[move(1, carrier, product), spend(1, amino), move(1, atp, amp), form(1, ppi)],
                   publish_extent=True)


bound = cell.stock(cytosol, "eef1a1_gtp_ser_trna", U)
waiting = cell.stock(cytosol, "serine_waiting_80s", U)
returned = cell.stock(cytosol, "recycled_trna_ser", U)
delivery = SerineDelivery(bound=bound, waiting=waiting, free=returned, charged=ser.charged,
                          loaded=loaded, inactive=inactive, ready=ready, phosphate=ser.phosphate_c).named("ser_delivery_serinedelivery")
reuse = ReuseSerineCarrier(enzyme=ser.sars1, carrier=returned, product=ser.charged,
                           amino=ser.serine, atp=ser.atp_c, amp=ser.amp, ppi=ser.ppi)
parts: tuple[Component, ...] = (delivery, reuse)
start: dict[Stock, Quantity] = {bound: 0 * U, waiting: 0 * U, returned: 0 * U}
