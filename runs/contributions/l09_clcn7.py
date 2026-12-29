"""Acid-driven chloride accumulation during a lysosomal loading pulse.

P51798 RHEA:29567 and PMID 21527911 support 2 Cl- per H+ and
required OSTM1. PMC10072274 macrophage phagosome observations
motivate the loading direction for an acidic lysosome. Compare
SLC12A9 ammonium release and CTNS export at equal pump drive.
Each exchange moves two chloride inward, one proton outward and
three negative charge equivalents inward. Assume fixed permissive
voltage, negligible reversal and no inferred pH from acid stock.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_slc12a9 import chloride
from runs.contributions.l08_zinc import lysosome, acid, displaced
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ChlorideAccumulation(Component):
    source = (
        "Count conducting CLCN7 sites in assembled ClC-7/OSTM1. "
        "Assume independent chloride encounters with the SLC12A9 "
        "1 U scale per encounter. Use CTNS proton dependence and "
        "turnover scale. Slow gating absorbed into active fraction."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(0.25 / (U * T), nonnegative=True)
    _available = cyt / (1 * U + cyt)
    exchange = cycle(rate=turnover * carrier * proton * _available * _available,
                     per_cycle=[move(2, cyt, lumen), move(1, proton, returned)],
                     publish_extent=True)


active = cell.stock(lysosome, "active_clcn7_ostm1_sites", U)
transport = ChlorideAccumulation(carrier=active, cyt=chloride_in, lumen=chloride,
                                 proton=acid, returned=displaced)
parts: tuple[Component, ...] = (
    transport,
    synthesis(active, 0 * U / T, source="Optional insertion pulse into closed salt cohort."),
    degradation(active, 0.1 / T, source="Borrow SLC12A9 10 T lifetime. No hours mapping."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
