"""Compare BICD2 loading and retrograde fusion under a RAB6A pulse.

Count one protected GTP-Rab and one COG octamer per complex.
Capture of a retrograde carrier releases Rab unchanged and passes
the tethered vesicle to the existing Golgi SNARE pairing step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_cog import cog, mobile, held
from runs.contributions.l11_ric1 import mobile as rab6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CogRabContact(Component):
    source = (
        "R-HSA-8849748 PMID 23239882 GTP-Rab6A interaction with "
        "COG6. Assume accessible COG6 in the assembled complex, one "
        "Rab6A-bearing Golgi unit per octamer. Treat recruitment as "
        "a competing state before motor loading. Assume it can receive "
        "a retrograde vesicle at the same 1 T unit-input rate as free "
        "COG. Borrow GBF1 2 T release and 2/T joint access. Hepatocyte "
        "total COG6 17800 copies (PMID 35579278 EV2 Table 3 row 10265) "
        "does not establish assembled availability or U conversion."
    )
    tether: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(bound, capacity=limit * bound, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    receive = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * tether * rab,
                 per_cycle=[move(1, tether, bound), spend(1, rab)], publish_extent=True)
    leave = cycle(rate=off * bound, per_cycle=[move(1, bound, tether), form(1, rab)])
    handoff = cycle(rate=receive * bound * vesicle,
                    per_cycle=[move(1, bound, held), spend(1, vesicle), form(1, rab)], publish_extent=True)


bound = cell.stock(cytosol, "golgi_cog_rab6a_gtp", U)
parts: tuple[Component, ...] = (
    CogRabContact(tether=cog, rab=rab6, bound=bound, vesicle=mobile, held=held),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
