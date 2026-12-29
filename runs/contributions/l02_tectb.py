"""Can CEACAM16 availability stabilize released β-tectorin?

PMC4115139 found roughly 30% less TECTB in mouse tectorial
membrane without CEACAM16 and reports association. Test reversible
protection from extracellular loss, without fitting that reduction.
PMC6881170 distinguishes GPI-linked tectorins from soluble CEACAM16.
Borrow a release delay from the α-tectorin mechanism. Neither the
cleaving enzyme nor exact anchor remnant is assigned to TECTB.

Use optional folded ER inputs in a cochlear supporting cell, one
already GPI-linked. Both use shared COPII but meet only outside.
At fixed TECTB vary CEACAM16 to compare coat occupancy and retained
matrix TECTB. Count one binding equivalent of each in the complex,
one coat per loaded state and one remnant per released chain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TectorinRelease(Component):
    source = "Match surface delivery at 2 T mean residence before irreversible net detachment."
    tether: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    shed = cycle(rate=release * tether, per_cycle=[move(1, tether, outside), form(1, stub)],
                 publish_extent=True)


class MatrixProtection(SkaPairing):
    source = "Assume 1/(U T) association and 2 T protection. CEACAM16 oligomerization unresolved."


def delivery(name, endpoint):
    cargo, loaded, transit, golgi, arrived = states = tuple(
        cell.stock(cytosol, stage + "_" + name, U)
        for stage in ("er", "copii", "outbound", "golgi", endpoint)
    )
    return states, (
        Budding(cargo=cargo, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named(name + "_bud"),
        SurfaceDelivery(arrived=golgi, exposed=arrived).named(name + "_deliver"),
    )


beta, membrane = delivery("gpi_tectb", "apical")
partner, soluble = delivery("ceacam16", "outside")
released, stub, bound = tuple(cell.stock(cytosol, label, U) for label in (
    "outside_tectb", "apical_tectb_anchor_remnant", "matrix_tectb_ceacam16",
))
parts: tuple[Component, ...] = (
    *membrane, *soluble,
    TectorinRelease(tether=beta[-1], outside=released, stub=stub),
    MatrixProtection(first=released, second=partner[-1], pair=bound).named("tectb_matrixprotection"),
    Access(pool=released).named("tectb_access"),
    # TECTB and the l02_tecta sheet draw on the same soluble CEACAM16.
    Access(pool=partner[-1]).named("outside_ceacam16_access"),
    degradation(released, 0.1/T, source="Assume unretained TECTB leaves patch after five contact times."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*beta, *partner, released, stub, bound)}
