"""Supply full-length UTRN and follow the remaining MYO1A-accessible tracks.

Use an effective cohort already localized to the cortex. The Golgi
dystroglycan route loses receptor identity at generic cargo delivery, so
surface cargo is not counted as specific UTRN binding capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CostamericSpan(Component):
    source = (
        "P46939 row 276513 IDA. PMC111123 full-length utrophin bound "
        "F-actin in vitro at 1:14, Kd ~0.2 micromolar. Borrow footprint "
        "for ACTB. Assume continuous long tracks and complete masking "
        "during lateral attachment, including protection from turnover. "
        "No direct MYO1A displacement inferred. Set binding hazard 1/T "
        "at 1 U free UTRN and mean residence 4 T for sustained coverage, "
        "without converting measured affinity to arbitrary U."
    )
    free: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    spans: Stock = reads_amount(U)
    association = parameter(1 / (14 * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    cover = cycle(rate=association * free * tracks,
                  per_cycle=[spend(1, free), spend(14, tracks), form(1, spans)])
    uncover = cycle(rate=release * spans,
                    per_cycle=[spend(1, spans), form(1, free), form(14, tracks)])


free = cell.stock(cytosol, "cortical_utrn", U)
spans = cell.stock(cytosol, "utrn_actb14", U)
coating = CostamericSpan(free=free, tracks=filament, spans=spans)
parts: tuple[Component, ...] = (coating,)
# No added costameric cohort by default. Each span retains 14 ACTB and one UTRN.
start: dict[Stock, Quantity] = {free: 0 * U, spans: 0 * U}
