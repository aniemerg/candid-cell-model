"""Carry a CLOCK-dependent endothelial SERPINE1 pulse to vitronectin.

R-HSA-5663124 and PMID 12738229 support human promoter activation.
Choose CLOCK:BMAL1 and collapse the E-boxes to one promoter unit.
Borrow active extracellular matrix delivery from PMID 1705551 and
restrict to a short pulse before latency. ER and matrix labels use
the existing cytosol indexing. Assume rapid targeting, permissive
folding and processing, and count only the secretion-competent share.

At 0.001 U sites compare limited and available CLOCK with no initial
matrix PAI-1. Follow COPII availability, matrix occupancy and competing
adhesion. Count one CLOCK dimer per occupied promoter and one chain
through precursor, ER, COPII, transit, Golgi, free, masked or trapped
forms. Return Sec61 with one signal fragment and COPII on uncoating.
No separate external source or new matrix consumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr, l05_preprogip as er
from runs.contributions.l02_vtn import active
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_clock import clock_bmal1
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class PaiSite(PromoterBinding):
    source = "PMID 12738229. Borrow CLOCK 1/(U T) accessible binding and 2 T dwell."


class PaiOutput(MNTTemplate):
    source = "PMID 12738229. Assume rapid export and one message per weighted completion."


class PaiTransit(er.GipSignalRemoval):
    source = "P05121. Borrow preproGIP 1/(U T) Sec61 capture and SPC 1/T at saturation."


class PaiDelivery(Component):
    source = "PMID 1705551. Assume constitutive export at COPII transit scale, transport work implicit."
    source_pool: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(0.8 / T, nonnegative=True)
    deliver = flow(source=source_pool, target=outside, rate=transit * source_pool, publish_total=True)


vacant = cell.stock(nucleus, "serpine1_clock_site", U)
bound = cell.stock(nucleus, "serpine1_clock_bmal1", U)
stocks = tuple(cell.stock(cytosol, "serpine1_" + key, U) for key in (
    "mrna", "inactive_mrna", "ribosomes", "targeted", "sec61", "signal", "er", "copii", "outbound", "golgi",
))
message, inactive, engaged, cargo, occupied, signal, processed, loaded, outbound, golgi = stocks
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, bound, *stocks)}
parts: tuple[Component, ...] = (
    PaiSite(free=clock_bmal1, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    PaiOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("serpine1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_serpine1"),
    PaiTransit(cargo=cargo, channel=er.site, occupied=occupied, enzyme=er.active,
               processed=processed, signal=signal),
    Budding(cargo=processed, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi)
    .named("serpine1_export"),
    PaiDelivery(source_pool=golgi, outside=active),
)
