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
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_adar2 as export, l05_cap as cap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ApoConformation(Component):
    source = (
        "R-HSA-77607, PMID 15659357. NMR supports a folded recognition " 
        "state. Assume equal unbound conformer residence of 0.5 T so " 
        "exchange competes with A1CF recognition. Compare equal total " 
        "RNA starting open or folded for early A1CF occupancy. Both " 
        "states remain eligible for TAP capture at the same rate."
    )
    unfolded: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    close_rate = parameter(2 / T, nonnegative=True)
    open_rate = parameter(2 / T, nonnegative=True)
    fold = flow(source=unfolded, target=folded, rate=close_rate * unfolded)
    relax = flow(source=folded, target=unfolded, rate=open_rate * folded)


class ApoRecognition(cap.CapPartner):
    source = "Assume 2/T capture at 1 U A1CF and 2 T residence for the RNA-binding unit."


incoming = cell.stock(nucleus, "intestinal_apob_unedited", U)
folded = cell.stock(nucleus, "intestinal_apob_folded", U)
a1cf = cell.stock(nucleus, "free_a1cf", U)
bound = cell.stock(nucleus, "a1cf_apob", U)
loaded = cell.stock(nucleus, "tap_apob_unedited", U)
folded_loaded = cell.stock(nucleus, "tap_apob_folded", U)
message = cell.stock(cytosol, "intestinal_apob_unedited", U)
parts: tuple[Component, ...] = (
    ApoConformation(unfolded=incoming, folded=folded),
    cap.CapAccess(cap=folded).named("apob_folded_access"),
    export.HostDelivery(nuclear=folded, receptor=export.tap.pair, loaded=folded_loaded,
                        message=message).named("apob_folded_delivery"),
    ApoRecognition(cap=folded, partner=a1cf, occupied=bound),
    cap.CapAccess(cap=incoming).named("apob_unedited_access"),
    export.HostDelivery(nuclear=incoming, receptor=export.tap.pair, loaded=loaded,
                        message=message).named("apob_unedited_delivery"),
)
start: dict[Stock, Quantity] = {
    folded: 0 * U, folded_loaded: 0 * U,
    incoming: 0 * U, a1cf: 0 * U, bound: 0 * U, loaded: 0 * U, message: 0 * U,
}
