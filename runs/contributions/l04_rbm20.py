"""PMC4109538, cardiac RBM20 binding and repression of RYR2 cassette
inclusion. PMID 17322175 finds both forms at the SR in cardiomyocytes.
Follow only the SR-destined cohort and pool both products after translation.
No variant-specific channel behavior inferred. Optional cardiac pulse.

At matched precursor compare early free ribosomes and later SR subunit
supply with and without RBM20. Count precursor, occupied and both stable
templates once each. Each completed translation releases one ribosome
and delivers one subunit. Four subunits enter a channel downstream.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ryr2 import subunits
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CardiacSplicing(Component):
    source = (
        "Assume RBM20 commitment competes with inclusion on a 1 T "
        "scale at unit input. Allow one additional 1 T bound stage "
        "for the repressed route. Export implicit in both completions."
    )
    pre: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    included: Stock = reads_amount(U)
    skipped: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    finish = parameter(1 / T, nonnegative=True)
    include = flow(source=pre, target=included, rate=finish * pre)
    engage = cycle(rate=capture * pre * factor,
                   per_cycle=[move(1, pre, occupied), spend(1, factor)])
    skip = cycle(rate=finish * occupied,
                 per_cycle=[move(1, occupied, skipped), form(1, factor)], publish_extent=True)


pre, factor, occupied = (
    cell.stock(nucleus, name, U) for name in ("ryr2_pre", "free_rbm20", "rbm20_ryr2")
)
included, skipped, busy_in, busy_out = (
    cell.stock(cytosol, name, U) for name in
    ("ryr2_plus24", "ryr2_no24", "ryr2_plus24_ribosomes", "ryr2_no24_ribosomes")
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("ryr2_pre_access"),
    CardiacSplicing(pre=pre, factor=factor, occupied=occupied, included=included, skipped=skipped),
    # Roughly ten ACTB lengths. Assume identical elongation and rapid SR insertion.
    tr.Translation(message=included, free=tr.free, engaged=busy_in, product=subunits,
                   turnover=0.1 / T).named("ryr2_plus24_translation"),
    tr.Translation(message=skipped, free=tr.free, engaged=busy_out, product=subunits,
                   turnover=0.1 / T).named("ryr2_no24_translation"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (pre, factor, occupied, included, skipped, busy_in, busy_out)
}
