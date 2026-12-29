"""R-HSA-2396083. Schwann-like surface access to laminin-211.

PMID 15824137 reports LG-mediated anchorage of laminins 1 and 2
on Schwann cells. Treat one exposed sulfatide as one docking site
without resolving membrane clusters. The gamma1 nidogen site remains
accessible as in l02_sarcolemma. Restrict this pulse to the first
anchoring contact, without inferring exclusion of subsequent receptors.
Include both anchored states in surface lipid and laminin balances.
Only the ternary complex also carries nidogen.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l02_gal3st1 import sulfatide
from runs.contributions.l05_laminin211 import outside, retained
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_laminin111 import nidogen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SulfatideAnchorage(Component):
    source = (
        "Assume nonlimiting vesicle traffic and outward exposure after "
        "1 T mean transit from Golgi. Borrow laminin-211 association and "
        "release scales for both LG and gamma1 contacts. Keep surface "
        "lipid in the outer leaflet throughout the pulse."
    )
    golgi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    expose = flow(source=golgi, target=surface, rate=delivery * golgi)
    dock = cycle(
        rate=association * surface * trimer,
        per_cycle=[spend(1, surface), move(1, trimer, anchored)],
        publish_extent=True,
    )
    undock = cycle(
        rate=release * anchored,
        per_cycle=[form(1, surface), move(1, anchored, trimer)],
    )
    attach = cycle(
        rate=association * surface * matrix,
        per_cycle=[spend(1, surface), move(1, matrix, ternary)],
    )
    detach = cycle(
        rate=release * ternary,
        per_cycle=[form(1, surface), move(1, ternary, matrix)],
    )
    link = cycle(
        rate=association * linker * anchored,
        per_cycle=[spend(1, linker), move(1, anchored, ternary)],
    )
    unlink = cycle(
        rate=release * ternary,
        per_cycle=[form(1, linker), move(1, ternary, anchored)],
    )


surface = cell.stock(cytosol, "surface_sulfatide", U)
anchored = cell.stock(cytosol, "sulfatide_laminin211", U)
ternary = cell.stock(cytosol, "sulfatide_laminin211_nidogen", U)
binding = SulfatideAnchorage(
    golgi=sulfatide, surface=surface, trimer=outside, matrix=retained,
    linker=nidogen, anchored=anchored, ternary=ternary,
)
parts: tuple[Component, ...] = (
    binding, Access(pool=surface).named("sulfatide_access"),
    Access(pool=anchored).named("lipid_laminin_access"),
    Access(pool=ternary).named("lipid_laminin_nidogen_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, anchored, ternary)}
