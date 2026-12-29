"""Reactome R-HSA-2889036, conditional embryonic cell transcript.

PMID 19966271 human embryonic stem cells supports LIN28 binding to
OCT4 coding RNA and suggests RNA helicase A involvement. Resolve an
additional initiation route from occupied RNA as a hypothesis. Include
the same basal translation for either binding state. Count a stable
message pulse and permit existing chains to finish. Rapid import of
the full-length nuclear isoform assumed. Free LIN28A is shared with
TUT4 recruitment, so occupancy changes the available pre-let-7 pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_lin28a as lin, translation as tr
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class AssistedInitiation(Component):
    source = (
        "Borrow LIN28A unit encounter and 2 T residence. One effective "
        "site per message, one additional start/T at unit stocks and "
        "one effective ATP per DHX9-assisted start as for eIF4A scanning. "
        "Assume release of LIN28A upon productive remodeling."
    )
    factor: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    bind = cycle(rate=lin.route.capture * factor * message,
                 per_cycle=[move(1, message, occupied), spend(1, factor)])
    detach = cycle(rate=lin.route.release * occupied,
                   per_cycle=[move(1, occupied, message), form(1, factor)])
    assist = cycle(rate=activity * occupied * helicase * ribosome * atp,
                   per_cycle=[move(1, occupied, message), form(1, factor), move(1, ribosome, engaged),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


message, occupied, engaged, loaded, dhx9 = (cell.stock(cytosol, key, U) for key in (
    "oct4_message", "lin28a_oct4_message", "oct4_engaged", "lin28a_oct4_engaged", "active_dhx9",
))
oct4 = cell.stock(nucleus, "free_oct4a", U)
parts: tuple[Component, ...] = (
    AssistedInitiation(factor=lin.factor, message=message, occupied=occupied, helicase=dhx9,
                       ribosome=tr.free, engaged=engaged, atp=atp_c, adp=adp_c, pi=phosphate_c).named("oct4_assistedinitiation"),
    lin.Access(pool=occupied).named("lin28a_oct4_access"),
    # The free message is drawn by LIN28A capture and by its decay, and
    # free OCT4 by its loss and by its own element, both added in
    # l07_oct4_autoloop. Their one policy each sits here with the owner.
    lin.Access(pool=message).named("oct4_message_access"),
    lin.Access(pool=oct4).named("free_oct4a_access"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=oct4).named("translate_oct4"),
    tr.Translation(message=occupied, free=tr.free, engaged=loaded, product=oct4).named("translate_bound_oct4"),
    synthesis(dhx9, 0 * U / T, source="Optional cytosolic helicase fraction."),
    degradation(dhx9, 0.1 / T, source="Borrow LIN28A lifetime."),
    degradation(oct4, 0.05 / T, source="Assume 20 T nuclear residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, occupied, engaged, loaded, dhx9, oct4)}
