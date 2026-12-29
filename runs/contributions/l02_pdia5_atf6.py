"""PMID 24636989 cell evidence for PDIA5-dependent ATF6 packaging.
PMC8944254 supports export of 467-linked dimers and ERp18 reduction.
Select a permissive ER exit cohort. Hypothesize one intrachain bridge
rearranges into one interchain bridge upon encounter with a reduced
monomer. Neither exact chemistry nor a stable direct complex is established.
Count two independently cleavable Golgi protomer equivalents per dimer
without resolving disulfide fate in luminal cleavage fragments.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_pdia5 import free
from runs.contributions.l02_erp18 import monomers, dimers
from runs.contributions.l07_atf6 import coat, arrived, s
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Atf6Exchange(Component):
    source = (
        "Assume CALR-like 0.5/(U T) encounter, 1 T resolution at "
        "unit reduced partner. One coat slot per dimer and 1 T "
        "presentation delay in Golgi. No net change in thiol count."
    )
    enzyme: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    presentation = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * enzyme * closed,
                 per_cycle=[move(1, closed, mixed), spend(1, enzyme)])
    resolve = cycle(rate=exchange * mixed * reduced,
                    per_cycle=[move(1, mixed, paired), spend(1, reduced), form(1, enzyme)])
    expose = cycle(rate=presentation * golgi, per_cycle=[spend(1, golgi), form(2, sites)],
                   publish_extent=True)


closed, mixed, loaded, outbound = states = tuple(cell.stock(cytosol, name, U) for name in (
    "atf6_intrachain", "pdia5_atf6_mixed", "atf6_dimer_copii", "atf6_dimer_outbound",
))
delivered = s.golgi_stock("atf6_dimer_arrival")
parts: tuple[Component, ...] = (
    Access(pool=monomers).named("atf6_reduced_access"),
    Access(pool=dimers).named("atf6_dimer_access"),
    Atf6Exchange(enzyme=free, closed=closed, mixed=mixed, reduced=monomers, paired=dimers,
                 golgi=delivered, sites=arrived),
    coat.Budding(cargo=dimers, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=delivered).named("atf6_dimer_export"),
)
# Compare CALR occupancy and Golgi arrivals. Count two ATF6 per
# dimer through delivery and one per mixed state or exposed site.
start: dict[Stock, Quantity] = {p: 0 * U for p in (*states, delivered)}
