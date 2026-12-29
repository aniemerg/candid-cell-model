"""Q9H0G5. Human HEK293T CD44 v5 reporter (PMC4813587)
supports NSrp70 counteracting SRSF1-driven exclusion. Represent
opposing commitments on the existing Sam68-responsive precursor.
Use one effective factor per RNA, without inferring a requirement
for mutually exclusive binding sites. SRSF2 omitted. Borrow the
Sam68 branch 1 T capture at unit factor and 1 T resolution.
Compare v5 export and SRSF1 available for U1 bridging at fixed
CD44 input while varying free NSRP1. Count one message in either
intermediate and recycle the same factor at resolution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_sam68 as cd44
from runs.contributions.l04_srpk3 import ready
from runs.nuclear_inventory import cell, nucleus


class V5Commitment(Component):
    source = __doc__
    precursor: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * factor * precursor,
                 per_cycle=[move(1, precursor, occupied), spend(1, factor)])
    resolve = cycle(rate=processing * occupied,
                    per_cycle=[move(1, occupied, product), form(1, factor)], publish_extent=True)


nsrp1 = cell.stock(nucleus, "available_nsrp1", U)
enhanced = cell.stock(nucleus, "cd44_v5_nsrp1", U)
repressed = cell.stock(nucleus, "cd44_v5_srsf1", U)
parts: tuple[Component, ...] = (
    V5Commitment(precursor=cd44.precursor, factor=nsrp1, occupied=enhanced,
                 product=cd44.included).named("cd44_nsrp1"),
    V5Commitment(precursor=cd44.precursor, factor=ready, occupied=repressed,
                 product=cd44.skipped).named("cd44_srsf1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nsrp1, enhanced, repressed)}
