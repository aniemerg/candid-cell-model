"""At matched ER FGF21 and background secretory cargo vary YIPF6.
Compare free coat and cumulative surface delivery of competing cargo.
Count YIPF6 in bound, selected, traveling and recycling forms. Count
one coat slot per selected or bulk loaded unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FgfSorting(Component):
    source = (
        "Q96EC8 PMID 28286305 Golgi localization. PMC6660779 mouse "
        "hepatocytes support YIPF6 selection of FGF21 and increased "
        "secretion upon loss in a high-load context. Extrapolate to "
        "human secretory cargo with parallel bulk escape. Assume 1:1 "
        "binding at 1/(U T), 2 T dissociation and standard COPII rates "
        "for both routes. The extra binding delay and receptor return "
        "can limit throughput. Use 0.8/T effective Golgi return as "
        "for COPI transit, return machinery buffered."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    empty: Stock = reads_amount(U)
    unloading = parameter(1 / T, nonnegative=True)
    recycling = parameter(0.8 / T, nonnegative=True)
    load = cycle(rate=binding * receptor * cargo,
                 per_cycle=[move(1, cargo, bound), spend(1, receptor)])
    release = cycle(rate=escape * bound, per_cycle=[move(1, bound, cargo), form(1, receptor)])
    unload = cycle(rate=unloading * arrived, per_cycle=[move(1, arrived, golgi), form(1, empty)],
                   publish_extent=True)
    restore = flow(source=empty, target=receptor, rate=recycling * empty, publish_total=True)


class GolgiRetention(SkaPairing):
    source = (
        "Q9Y548 PMID 28286305 stable YIPF1-YIPF6 Golgi complex. "
        "Test one YIPF1 retaining one cargo-free YIPF6 after assumed "
        "1/T unloading, delaying its return without holding FGF21. "
        "Borrow cargo encounter 1/(U T), assume slower escape 0.2/T. "
        "Vary YIPF1 and follow subsequent ER capture. Count free and "
        "paired YIPF6 in receptor totals. Hold YIPF1 stable over pulse."
    )


class FgfSecretion(Component):
    source = "Pool final soluble export at surface cargo transit scale 0.5/T."
    golgi: Stock = reads_amount(U)
    exterior: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    release = flow(source=golgi, target=exterior, rate=transit * golgi, publish_total=True)


free, er, bound, bulk, outbound, selected, traveling, arrived, golgi, outside = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_yipf6", "er_fgf21", "er_yipf6_fgf21", "copii_fgf21", "outbound_fgf21",
        "copii_yipf6_fgf21", "outbound_yipf6_fgf21", "golgi_yipf6_fgf21", "golgi_fgf21", "outside_fgf21",
    )
)
empty, one, pair = (cell.stock(cytosol, name, U) for name in (
    "golgi_unloaded_yipf6", "golgi_yipf1", "golgi_yipf1_yipf6"))
parts: tuple[Component, ...] = (
    GolgiRetention(first=one, second=empty, pair=pair, off=0.2 / T).named("yipf6_golgiretention"),
    Access(pool=empty).named("golgi_yipf6_access"),
    FgfSorting(receptor=free, empty=empty, cargo=er, bound=bound, arrived=arrived, golgi=golgi),
    coat.Budding(cargo=er, capacity=coat.free, loaded=bulk, outbound=outbound, arrived=golgi).named("fgf21_bulk"),
    coat.Budding(cargo=bound, capacity=coat.free, loaded=selected, outbound=traveling,
                 arrived=arrived).named("fgf21_selected"),
    FgfSecretion(golgi=golgi, exterior=outside),
    Access(pool=free).named("yipf6_access"),
    Access(pool=er).named("fgf21_access"),
    Access(pool=bound).named("yipf6_fgf21_access"),
    synthesis(free, 0 * U / T, source="Optional YIPF6 pulse."),
    degradation(free, 0.05 / T, source="Assume 20 T lifetime when free."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, empty, one, pair)}

