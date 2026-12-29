"""Feed the existing nuclear U6 pathway from a short-end cohort.

Q9H6E5 RHEA:14785. PMID 28589955 Fig 2e, recombinant human TUT1
steady-state incorporation on U6-u4: UTP Km 59 micromolar, kcat
0.059/s versus ATP 1380 micromolar, 0.002/s. Resolve productive
uridylation only. Neither off-pathway adenylation nor competition
between nucleotides follows quantitatively from separate assays.
Use the UTP saturation form, not physical rates or concentrations.

Assume one remaining transfer to reach the early U6 cohort. Timing
relative to internal marks is unresolved. Existing USB1 packaging
includes subsequent end trimming. Compare 0.1 vs 1 U active TUT1 at
matched short RNA, UTP and thiamine pulses. Track U6 delivery versus
TPK1 substrate availability. Each extension moves one U6 and yields
one PPi, retaining one added UMP until implicit downstream trimming.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_mettl16 import early
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_tpk1 import utp
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class U6Extension(Component):
    source = (
        "Q9H6E5. Assume rapid UTP and PPi exchange, low primer occupancy "
        "and 1/T hazard at 1 U enzyme and saturating UTP. Assume 1 U "
        "half-response and a common UTP mobilization limit of 2/T."
    )
    short: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    extend = cycle(
        rate=activity * enzyme * short * donor / (donor + 1 * U),
        per_cycle=[move(1, short, extended), spend(1, donor), form(1, spent)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_tut1", U)
short = cell.stock(nucleus, "short_end_u6", U)
route = U6Extension(short=short, extended=early, enzyme=active, donor=utp, spent=ppi)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Effective active nuclear supply at 1 U reference."),
    degradation(active, 0.1 / T, source="Borrow USB1 10 T turnover time."),
)
start: dict[Stock, Quantity] = {active: 1 * U, short: 0 * U}
