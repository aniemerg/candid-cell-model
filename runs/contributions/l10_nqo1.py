"""P15559 RHEA:46160. Cytosolic two-electron reduction by NQO1.

UniProt cites PMID 8999809 for 220 µM NADH and 2.7 µM menadione.
Use the NADH scale only (2.2 U at assumed 100 µM/U), with an
unspecified common quinone as in l03_nqo2. Restrict to the NADH
branch. Each reduced site holds one donated electron pair until
transfer to a quinone, which then becomes unavailable to NQO2 for
NRH oxidation. Include reduced sites in the electron balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_nqo2 import quinol, quinone
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class QuinoneRelay(Component):
    source = (
        "UniProt P15559 ping-pong mechanism. Treat FAD sites in dimers "
        "as independent. Use apparent NADH Km as a provisional half-site "
        "scale. Assume 1 U quinone midpoint and 1/T per half reaction, "
        "buffered protons and stable reduced enzyme during this pulse."
    )
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduction = parameter(1 / T, nonnegative=True)
    oxidation = parameter(1 / T, nonnegative=True)
    load = cycle(
        rate=reduction * oxidized * donor / (2.2 * U + donor),
        per_cycle=[move(1, oxidized, reduced), move(1, donor, spent)],
    )
    unload = cycle(
        rate=oxidation * reduced * acceptor / (1 * U + acceptor),
        per_cycle=[move(1, reduced, oxidized), move(1, acceptor, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "nqo1_fad_sites", U)
reduced = cell.stock(cytosol, "nqo1_fadh2_sites", U)
relay = QuinoneRelay(
    oxidized=active, reduced=reduced, donor=nadh, spent=nad, acceptor=quinone, product=quinol,
)
parts: tuple[Component, ...] = (
    relay, Access(pool=active).named("nqo1_access"), Access(pool=quinone).named("quinone_access"),
    synthesis(active, 0.05 * U / T, source="Borrow NQO2 supply for one U oxidized sites."),
    degradation(active, 0.05 / T, source="Borrow NQO2 lifetime of 20 T for oxidized sites."),
)
start: dict[Stock, Quantity] = {active: 1 * U, reduced: 0 * U}
