"""PMID 25623890 reports repression of human CD44 V10 inclusion
by hnRNP L via the upstream intron. Use a distinct supplied cohort
with other variable exons unspecified, separate from the V5 pulse.
Assume capture commits to exclusion and other factors are permissive.

Compare added CD44 precursor at matched nuclear L and HNRNPL precursor
for poison exon formation. One L is unavailable until V10 skipping.
Count one RNA among precursor, bound, either product, its TAP cargo
or its stable cytosolic message. No inferred adhesion effect.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_hnrnpl as auto, l04_adar2 as export
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class V10Repression(Component):
    source = "Borrow 1 T capture at unit L and 1 T resolution from HNRNPL autoregulation."
    precursor: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    included: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    resolution = parameter(1 / T, nonnegative=True)
    include = flow(source=precursor, target=included, rate=resolution * precursor)
    bind = cycle(rate=capture * factor * precursor,
                 per_cycle=[move(1, precursor, bound), spend(1, factor)])
    skip = cycle(rate=resolution * bound, per_cycle=[move(1, bound, skipped), form(1, factor)])


precursor, bound, included, skipped, loaded, alternate = (
    cell.stock(nucleus, key, U) for key in (
        "cd44_v10_precursor", "cd44_hnrnpl", "cd44_v10", "cd44_skip10", "tap_cd44_v10", "tap_cd44_skip10",
    )
)
first = cell.stock(cytosol, "cd44_v10_message", U)
second = cell.stock(cytosol, "cd44_skip10_message", U)
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("cd44_v10_access"),
    V10Repression(precursor=precursor, factor=auto.free, bound=bound, included=included, skipped=skipped),
    export.HostDelivery(nuclear=included, receptor=export.tap.pair, loaded=loaded,
                        message=first).named("cd44_v10_export"),
    export.HostDelivery(nuclear=skipped, receptor=export.tap.pair, loaded=alternate,
                        message=second).named("cd44_skip10_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    precursor, bound, included, skipped, loaded, alternate, first, second,
)}
