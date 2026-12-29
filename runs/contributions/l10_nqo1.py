"""P15559 RHEA:46160. Cytosolic two-electron reduction by NQO1.

UniProt cites PMID 8999809 for 220 µM NADH and 2.7 µM menadione.
Use the NADH scale only (2.2 U at assumed 100 µM/U), with an
unspecified common quinone as in l03_nqo2. MAR03047 adds NADPH
and a separate TTPA-derived acceptor. Compare generic quinol supply
at fixed NAD(P)H with varying surface vitamin E delivery. Include
TTPA cargo, quinone and hydroquinone in the vitamin balance.
Each reduced site holds one donated electron pair until
transfer to a quinone, which then becomes unavailable to NQO2 for
NRH oxidation. Include reduced sites in the electron balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_nqo2 import quinol, quinone
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l11_ttpa import surface
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VitaminOxidation(Component):
    source = (
        "PMID 9271353 tocopherol oxidation product. Assume effective "
        "0.01/T conversion at fixed background oxidant exposure with "
        "rapid access of membrane quinone to cytosolic enzyme. This "
        "boundary absorbs two oxidizing equivalents per vitamin."
    )
    surface: Stock = reads_amount(U)
    quinone: Stock = reads_amount(U)
    exposure = parameter(0.01 / T, nonnegative=True)
    oxidize = flow(source=surface, target=quinone, rate=exposure * surface, publish_total=True)


class QuinoneRelay(Component):
    source = (
        "UniProt P15559 ping-pong mechanism. Treat FAD sites in dimers "
        "as independent. Use apparent NADH Km as a provisional half-site "
        "scale. Assume 1 U quinone midpoint and 1/T per half reaction, "
        "buffered protons and stable reduced enzyme during this pulse. "
        "Borrow NADH midpoint for NADPH. PMID 9271353 human NQO1 "
        "apparent alpha-tocopheryl quinone Km 370 µM maps to 3.7 U. "
        "Use as an occupancy proxy, retaining 1/T because 5600/min "
        "in vitro does not establish membrane presentation or T."
    )
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    hydroquinone: Stock = reads_amount(U)
    reduction = parameter(1 / T, nonnegative=True)
    oxidation = parameter(1 / T, nonnegative=True)
    _load = reduction * oxidized / (2.2 * U + donor + alternate)
    _unload = oxidation * reduced / (1 + acceptor / (1 * U) + vitamin / (3.7 * U))
    load_phosphate = cycle(
        rate=_load * alternate,
        per_cycle=[move(1, oxidized, reduced), move(1, alternate, returned)], publish_extent=True,
    )
    reduce_vitamin = cycle(
        rate=_unload * vitamin / (3.7 * U),
        per_cycle=[move(1, reduced, oxidized), move(1, vitamin, hydroquinone)], publish_extent=True,
    )
    load = cycle(
        rate=_load * donor,
        per_cycle=[move(1, oxidized, reduced), move(1, donor, spent)],
    )
    unload = cycle(
        rate=_unload * acceptor / (1 * U),
        per_cycle=[move(1, reduced, oxidized), move(1, acceptor, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "nqo1_fad_sites", U)
reduced = cell.stock(cytosol, "nqo1_fadh2_sites", U)
tq = cell.stock(cytosol, "alpha_tocopheryl_quinone", U)
tqh2 = cell.stock(cytosol, "alpha_tocopheryl_hydroquinone", U)
relay = QuinoneRelay(
    alternate=nadph, returned=nadp, vitamin=tq, hydroquinone=tqh2,
    oxidized=active, reduced=reduced, donor=nadh, spent=nad, acceptor=quinone, product=quinol,
)
parts: tuple[Component, ...] = (
    VitaminOxidation(surface=surface, quinone=tq),
    Access(pool=reduced).named("reduced_nqo1_access"),
    relay, Access(pool=active).named("nqo1_access"), Access(pool=quinone).named("quinone_access"),
    synthesis(active, 0.05 * U / T, source="Borrow NQO2 supply for one U oxidized sites."),
    degradation(active, 0.05 / T, source="Borrow NQO2 lifetime of 20 T for oxidized sites."),
)
start: dict[Stock, Quantity] = {active: 1 * U, reduced: 0 * U, tq: 0 * U, tqh2: 0 * U}
