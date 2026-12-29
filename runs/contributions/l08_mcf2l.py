"""O15068. PMC1698603 Dbs domain studies in human cells support
PI(4,5)P2-dependent RhoA activation beyond simple membrane targeting.
Select a pulse of accessible exchange factor. Assume one limiting
headgroup per competent unit, no requirement for CRAL-domain loading
in this fraction and no CDC42 branch. Binding enables exchange
without converting the lipid. Leave GDP/GTP recycling to l02_arhgap18.

At fixed membrane RhoA and inactive background GEF compare DIAPH1
elongation and available PLC substrate during recruitment. Include
the bound lipid in the PI(4,5)P2 count. Every RhoA activation releases
GDP and takes one GTP, without phosphate release until GAP action.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import membrane, signal, gtp, gdp
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DbsExchange(Component):
    source = (
        "Assume 1 T recruitment at unit lipid, 2 T residence and no "
        "loss while bound. Borrow l02_arhgap18 unit exchange hazard "
        "at 1 U bound GEF and GTP. Other docking partners buffered."
    )
    free: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=binding * lipid * free,
                 per_cycle=[move(1, free, held), spend(1, lipid)], publish_extent=True)
    leave = cycle(rate=release * held, per_cycle=[move(1, held, free), form(1, lipid)])
    load = cycle(rate=exchange * held * resting * donor,
                 per_cycle=[move(1, resting, ready), move(1, donor, released)], publish_extent=True)


free = cell.stock(cytosol, "accessible_mcf2l", U)
held = cell.stock(cytosol, "pip2_mcf2l", U)
parts: tuple[Component, ...] = (
    DbsExchange(free=free, lipid=pip2, held=held, resting=membrane, ready=signal,
                donor=gtp, released=gdp),
    Access(pool=free).named("mcf2l_access"),
    synthesis(free, 0 * U / T, source="Optional accessible Dbs supply."),
    degradation(free, 0.05 / T, source="Assume free lifetime ten times bound dwell."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
