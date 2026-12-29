"""Illustrative competing fates of engaged ribosome equivalents.

Only explicit stall challenges divert translation. The default challenge is
off by design, and the physiological incidence is unknown. U counts one
reusable ribosome set even during splitting, with its 40S reserved until
extraction. No damage marker or loss of intact ribosomes is assumed.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Stall(Component):
    source = (
        "R03 CPX-2656 Description (ECO:0005547, inferred), stalled substrate "
        "recognition and splitting pooled here. The independent challenge "
        "rates are synthetic and imply no gene specificity. A diverted "
        "engagement leaves the ordinary completion pathway without product."
    )
    engaged: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    hazard = parameter(0 / T, nonnegative=True)
    # Share competing exits proportionally above a synthetic joint rate limit.
    ceiling = parameter(4 / T, nonnegative=True)
    exits = share(engaged, capacity=ceiling * engaged, grant=proportional)
    divert = flow(source=engaged, target=waiting, rate=hazard * engaged, publish_total=True)


class Rescue(Component):
    source = (
        "R03 CPX-2656 Description and GO:0072344 (inferred complex). Pool "
        "NEMF recruitment, tagging and VCP-dependent extraction into binding "
        "and release. One slot per 60S-chain substrate is illustrative, "
        "not inferred from unresolved (0) multiplicities. Rates are synthetic."
    )
    waiting: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    reusable: Stock = reads_amount(U)
    chains: Stock = reads_amount(U)
    binding = parameter(3 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=binding * waiting * available,
        per_cycle=[spend(1, waiting), spend(1, available), form(1, occupied)],
        publish_extent=True,
    )
    extract = cycle(
        rate=turnover * occupied,
        per_cycle=[spend(1, occupied), form(1, available), form(1, reusable), form(1, chains)],
        publish_extent=True,
    )


waiting = cell.stock(cytosol, "stalled_60s_chains", U)
available = cell.stock(cytosol, "free_rqc_slots", U)
occupied = cell.stock(cytosol, "occupied_rqc_slots", U)
extracted = cell.stock(cytosol, "extracted_stalled_chains", U)
actb_stall = Stall(engaged=tr.actb_engaged, waiting=waiting).named("actb_stall")
aldh2_stall = Stall(engaged=tr.aldh2_engaged, waiting=waiting).named("aldh2_stall")
release = Rescue(
    waiting=waiting, available=available, occupied=occupied, reusable=tr.free, chains=extracted,
).named("rqc_rescue")
parts: tuple[Component, ...] = (actb_stall, aldh2_stall, release)
# Empty tracked cohort and arbitrary initial service capacity.
start: dict[Stock, Quantity] = {
    waiting: 0 * U, available: 0.1 * U, occupied: 0 * U, extracted: 0 * U,
}
