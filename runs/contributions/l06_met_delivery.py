"""BHMT2 and MTR supply Met to both initiator and elongator charging.
In a pulse of internal Met codons count free + charged + bound carriers.
One incorporated Met per advance, with rapid post-transfer tRNA release.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l04_elp3 import met
from runs.contributions.l05_bhmt2 import mars1
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_his_delivery import HistidineDelivery
from runs.contributions.l06_eef1b import inactive
from runs.contributions.l06_queuine import ready
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ElongatorMetCharging(Component):
    source = (
        "Human-GEM 2.2.0 MAR05143 P56192. Resolve the elongator fraction "
        "of cytosolic tRNA(Met). Borrow initiator charging 1/(U^3 T) "
        "from l05_bhmt2 assuming unsaturated MARS1 and equal specificity."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    charge = cycle(rate=activity * enzyme * amino * carrier * atp,
                   per_cycle=[move(1, carrier, product), spend(1, amino),
                              move(1, atp, amp), form(1, ppi)], publish_extent=True)


class MetDelivery(HistidineDelivery):
    source = (
        "Reactome R-HSA-156908. Assume elongator Met uses His delivery "
        "rates of 2/(U T) for capture and transfer, 0.2/T off, 3/T access."
    )


free = cell.stock(cytosol, "elongator_met_trna_free", U)
charged = cell.stock(cytosol, "elongator_met_trna_charged", U)
bound = cell.stock(cytosol, "eef1a1_gtp_elongator_met_trna", U)
waiting = cell.stock(cytosol, "internal_met_waiting_80s", U)
parts: tuple[Component, ...] = (
    ElongatorMetCharging(enzyme=mars1, amino=met, carrier=free, product=charged,
                         atp=atp_c, amp=amp, ppi=ppi),
    MetDelivery(bound=bound, waiting=waiting, free=free, charged=charged,
                loaded=loaded, inactive=inactive, ready=ready, phosphate=phosphate_c),
)
start: dict[Stock, Quantity] = {free: 1 * U, charged: 0 * U, bound: 0 * U, waiting: 0 * U}
