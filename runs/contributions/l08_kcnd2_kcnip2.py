"""Q9NS61. PMID 20709747 heterologous Kv4.2 studies support
KChIP2 coassembly and surface retention. Assume stable 4:4
complexes by analogy to Kv4.3 KChIP1 (doi:10.1038/nn1822).
Compare coexpression at zero arachidonate without mixed channels.

At matched opening drives vary KCND2 at fixed KChIP2 and KCND3.
Compare KChIP1 occupancy, Kv4.3 efflux and Na/K pump turnover.
Count four of each chain per closed, conducting or inactivated
channel and one external K gained per internal K lost on efflux.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_kcnd2 import pore, potassium_in, potassium_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kcnip2 import CardiacOutward, auxiliary
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kv42WithKchip2(CardiacOutward):
    source = (
        "Borrow Kv4.3 KChIP2 recruitment 0.25/(U T), 2/T inactivation "
        "and 1/(U T) permeability. Hold assembled channels at surface "
        "during a single imposed pulse and leave drive off by default."
    )


resting, conducting, inactive = (
    cell.stock(cytosol, state + "_kv42_kcnip2", U) for state in ("resting", "open", "inactive")
)
parts: tuple[Component, ...] = (
    Kv42WithKchip2(pore=pore, auxiliary=auxiliary, resting=resting, conducting=conducting,
                   inactive=inactive, inside=potassium_in, outside=potassium_out),
    Access(pool=pore).named("kcnd2_access"),
    Access(pool=auxiliary).named("kcnip2_access"),
    # One policy for resting channels. l12_dpp6_kcnip2 also draws on them.
    Access(pool=resting).named("resting_kv42_kcnip2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (resting, conducting, inactive)}
