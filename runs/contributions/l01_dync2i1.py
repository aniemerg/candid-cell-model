"""Resolve the WDR60 module upstream of variant-8 retrograde IFT.

Q8WVS4, PMIDs 25205765 and 25830415 support human dynein-2
intermediate and light chains. CPX-26366 specifies one DYNC2I1 and
one each DYNLT2B and DYNLT3. Supply a matched light pair with the
intermediate chain instead of counting them in the remaining set.
The latter holds DYNC2I2, two each of DYNC2H1, DYNC2LI1 and DYNLRB2.
All six DYNLL1 remain charged by l05_dynein8 alone.

Compare distal IFT-A return and available CPLANE substrate across
DYNC2I1 pulses. Count intermediate and light pair through recruitment,
completed partner sets and active motors including their retirement.
Supply resolved partners in place of the original scaffold pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dynein8 import scaffold
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Wdr60Loading(Component):
    source = (
        "Assume light pair engagement before joining the remaining "
        "partners. Use 1 T unit encounters matching variant-8 assembly "
        "and 2 T residence before commitment. Lump basal recruitment "
        "and ciliary delivery into the second encounter. No change "
        "in ATP demand or speed per active motor."
    )
    intermediate: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * intermediate * pair,
                    per_cycle=[move(1, intermediate, bound), spend(1, pair)])
    release = cycle(rate=off * bound,
                    per_cycle=[move(1, bound, intermediate), form(1, pair)])
    deliver = cycle(rate=bind * bound * rest,
                    per_cycle=[move(1, bound, arrived), spend(1, rest)], publish_extent=True)


intermediate, pair, bound, rest = (cell.stock(cytosol, name, U) for name in
    ("available_dync2i1", "dynlt2b_dynlt3", "dync2i1_dynlt2b_dynlt3", "dynein2v8_without_wdr60_module_lc8"))
parts: tuple[Component, ...] = (
    Wdr60Loading(intermediate=intermediate, pair=pair, bound=bound, rest=rest, arrived=scaffold),
    Access(pool=bound).named("wdr60_module_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (intermediate, pair, bound, rest)}
