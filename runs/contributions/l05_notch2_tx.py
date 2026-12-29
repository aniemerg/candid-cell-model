"""R-HSA-1912407 and NCBI Gene 4853. Pool receptor-coding
isoforms at one optional locus, using a small background Pol II
weight (0.001 U) and l07_cdh1 accessible chromatin rule. No
specific activator assigned. Assume 1 T maturation, normal bulk
mRNA export via NXF1-NXT1 and rapid adapter recycling. Borrow
l04_nxf1 capture and NUP98 passage. A held RNA temporarily
removes one export pair from ACTB. Compare NOTCH2 translation
with miR-34a at equal weight but different available receptor."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import flow
from runs import accessibility as ac
from runs.contributions import l04_nxf1 as tap, transcription as tx
from runs.contributions.l05_notch2 import message
from runs.contributions.l07_cdh1 import OccupiedCadherin


class NotchTwoExport(Component):
    source = __doc__
    available: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    delay = parameter(1 / T, nonnegative=True)
    maturation = flow(source=precursor, target=mature, rate=delay * precursor)
    capture = cycle(rate=tap.loading.capture * mature * pair,
                    per_cycle=[spend(1, mature), spend(1, pair), form(1, held)])
    deliver = cycle(rate=tap.loading.docking * held * (resident + primed),
                    per_cycle=[spend(1, held), form(1, message), form(1, pair)],
                    publish_extent=True)


available = cell.stock(nucleus, "notch2_available", U)
precursor = cell.stock(nucleus, "notch2_precursor", U)
mature = cell.stock(nucleus, "notch2_mature", U)
held = cell.stock(nucleus, "notch2_held", U)
reaction = NotchTwoExport(
    available=available,
    precursor=precursor,
    mature=mature,
    held=held,
    message=message,
    pair=tap.pair,
    resident=tap.resident,
    primed=tap.primed,
)
parts: tuple[Component, ...] = (reaction, OccupiedCadherin(
    bound=available, opened=ac.opened, closed=ac.closed, productive=ac.productive,
    actb=tx.actb_available, aldh2=tx.aldh2_available, rna=precursor,
).named("notch2_output"),)
start: dict[Stock, Quantity] = {
    available: 0 * U,
    precursor: 0 * U,
    mature: 0 * U,
    held: 0 * U,
}
