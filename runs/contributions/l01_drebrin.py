"""Optional DBN1 cohort. A decorated patch holds five polymerized ACTB units."""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DrebrinCoating(Component):
    source = (
        "R03 Q16643 row 450003, actin binding. PMID 17543276, purified "
        "drebrin-A in vitro: 5-6 actins per molecule, decreased attachment "
        "to myosin V without slower sliding. Borrow 5 as patch size. Assume "
        "covered subunits unavailable to MYO1A and other readers of accessible "
        "polymer, including turnover, until release. No speed change. "
        "Approximate sites by accessible subunits / 5, ignoring continuity. "
        "Assume one encounter per T at 1 U free DBN1 and mean residence 2 T. "
        "No conversion from model units to neuronal concentrations or seconds."
    )
    free: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    decorate = cycle(
        rate=capture * free * exposed * 0.2,
        per_cycle=[spend(1, free), spend(5, exposed), form(1, coated)],
    )
    uncover = cycle(
        rate=escape * coated,
        per_cycle=[spend(1, coated), form(5, exposed), form(1, free)], publish_extent=True,
    )


free = cell.stock(cytosol, "dbn1_available", U)
coated = cell.stock(cytosol, "dbn1_five_actb", U)
coating = DrebrinCoating(free=free, exposed=filament, coated=coated)
parts: tuple[Component, ...] = (coating,)
# No added cohort by default. Endogenous DBN1 is unspecified.
start: dict[Stock, Quantity] = {free: 0 * U, coated: 0 * U}
