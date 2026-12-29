"""R-HSA-77608, PMID 15659357. Track recognition of an intestinal
APOB message pulse by nuclear A1CF. PMID 24916387 supports an alternative
RBM47 route. Follow only the A1CF-eligible subset and do not imply a
universal requirement. Assume one accessible binding unit per RNA.
Bound RNA is unavailable for immediate unedited export until release.
Borrow reversible RNA capture from ARE binding and the shared TAP
export delay. No direct protein or lipoprotein yield from binding.

Compare 0 and 1 U A1CF with matched incoming APOB for receptor use
by other cargo. Count one A1CF per occupied message, one TAP per
loaded message and each message once across nuclear and cytosolic states.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_adar2 as export, l05_cap as cap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ApoRecognition(cap.CapPartner):
    source = "Assume 2/T capture at 1 U A1CF and 2 T residence for the RNA-binding unit."


incoming = cell.stock(nucleus, "intestinal_apob_unedited", U)
a1cf = cell.stock(nucleus, "free_a1cf", U)
bound = cell.stock(nucleus, "a1cf_apob", U)
loaded = cell.stock(nucleus, "tap_apob_unedited", U)
message = cell.stock(cytosol, "intestinal_apob_unedited", U)
parts: tuple[Component, ...] = (
    ApoRecognition(cap=incoming, partner=a1cf, occupied=bound),
    cap.CapAccess(cap=incoming).named("apob_unedited_access"),
    export.HostDelivery(nuclear=incoming, receptor=export.tap.pair, loaded=loaded,
                        message=message).named("apob_unedited_delivery"),
)
start: dict[Stock, Quantity] = {
    incoming: 0 * U, a1cf: 0 * U, bound: 0 * U, loaded: 0 * U, message: 0 * U,
}
