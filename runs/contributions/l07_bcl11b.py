"""An alternative EGFR promoter state in a basal keratinocyte context.

Q9C0K0 GO:0001228 IEA 670650 and mouse keratinocyte work PMC3575708
motivate an activating BCL11B state. Borrow the direction for human
EGFR. Exclusive occupancy with the existing ZIP–NuRD state is a model
hypothesis. No evidence of a shared binding motif is assumed.

At 0.01 U total promoter and 1 U ZGPAT, compare a closed BCL11B pulse
to no pulse. Assign bound and vacant promoter equal productive weight.
The only gain comes through protection from repression. With no ZGPAT,
binding alone therefore leaves total output unchanged. Sum both flow
totals for new EGFR messages and reuse the existing RNA decay route.
"""

from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_nkx28, l07_zgpat as zip_target, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class EpidermalBinding(l04_nkx28.PromoterBinding):
    source = "PMC3575708. Borrow the AFP gate and matched ZIP residence time."


class ProtectedOutput(zip_target.EgfrTemplate):
    source = "Assume one unit of output weight per BCL11B-occupied site."


factor = cell.stock(nucleus, "available_bcl11b", U)
bound = cell.stock(nucleus, "egfr_bcl11b", U)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
binding = EpidermalBinding(
    free=factor, vacant=zip_target.available, bound=bound, opened=ac.opened, closed=ac.closed,
)
output = ProtectedOutput(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=bound, message=zip_target.message,
)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=zip_target.available).named("egfr_promoter_access"), binding, output,
)
