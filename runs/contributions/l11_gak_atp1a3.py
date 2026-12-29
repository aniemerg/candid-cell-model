"""Optional neuronal post-ER pump cohort. At fixed coat demand compare
surface ATP1A3 and sodium export with a GAK pulse. Count one intact
alpha3-beta1-FXYD6 unit per state including held, plus surface loss.
Each held pump also counts as one GAK unavailable to uncoating.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_atp1a3 import active, ions, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gak import active as gak
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PumpSorting(Component):
    source = (
        "PMID 30623173, neuronal and heterologous assays support GAK "
        "marking at the Atp1a3 T705 site and surface sorting after ER "
        "exit. Select the GAK branch. Assume equivalent "
        "human site accessible in an assembled post-ER pump, transient "
        "1:1 capture, one ATP per mark. Assume immediate phosphatase "
        "reset at delivery to l08_atp1a3, buffered water. Use unit-input "
        "encounter and transfer, 2 T escape and export as for Golgi "
        "traffic. Include slower basal arrival at the 10 T surface "
        "turnover scale to allow residual unmarked delivery."
    )
    kinase: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    sorted_pump: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    export = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    capture = cycle(rate=binding * kinase * cargo, per_cycle=[move(1, cargo, held), spend(1, kinase)])
    detach = cycle(rate=escape * held, per_cycle=[move(1, held, cargo), form(1, kinase)])
    mark = cycle(rate=transfer * held * atp,
                 per_cycle=[move(1, held, sorted_pump), form(1, kinase), move(1, atp, adp)])
    deliver = cycle(rate=export * sorted_pump,
                    per_cycle=[move(1, sorted_pump, surface), form(1, pi)], publish_extent=True)
    bypass = cycle(rate=basal * cargo, per_cycle=[move(1, cargo, surface)], publish_extent=True)


cargo, held, marked = states = tuple(
    cell.stock(cytosol, name, U) for name in ("post_er_alpha3_pump", "gak_alpha3_pump", "sorted_phospho_alpha3_pump")
)
parts: tuple[Component, ...] = (
    Access(pool=cargo).named("alpha3_pump_sorting"),
    Access(pool=held).named("alpha3_release_or_mark"),
    PumpSorting(kinase=gak, cargo=cargo, held=held, sorted_pump=marked, surface=active,
                atp=atp_c, adp=adp_c, pi=ions.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
