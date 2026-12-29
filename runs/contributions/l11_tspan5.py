"""At fixed ADAM10 input compare CDH2 shedding and endosomal
NOTCH1 processing as TSPAN5 competes with TSPAN15. Include held
in both totals and endosomal TSPAN5 in the tetraspanin balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab14 import inside
from runs.contributions.l11_tspan15 import adam10
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Selection(SkaPairing):
    source = (
        "P62079 PMID 31792032 faster ADAM10 endocytosis with TSPAN5 "
        "than TSPAN15 in cultured cells. Borrow TSPAN15 effective "
        "capture 1/(U T), release 0.5/T for a committed surface subset."
    )


class Uptake(Component):
    source = (
        "Assume one TSPAN5 and one ADAM10 enter together with immediate "
        "endosomal separation. Choose 1/T entry versus protected TSPAN15 "
        "and independent 1/T tetraspanin return matching unit Rab14 "
        "recycling. Use existing endosomal protease for DTX4 cargo "
        "and Rab14 return. No additional ADAM10 synthesis or loss."
    )
    pair: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    uptake = cycle(rate=entry * pair, per_cycle=[move(1, pair, protease), form(1, internal)],
                   publish_extent=True)
    recycle = flow(source=internal, target=surface, rate=recovery * internal)


free, held, internal = (cell.stock(cytosol, name, U) for name in (
    "surface_tspan5", "surface_tspan5_adam10", "endosomal_tspan5"))
parts: tuple[Component, ...] = (
    Selection(first=free, second=adam10, pair=held),
    Uptake(pair=held, protease=inside, internal=internal, surface=free),
    Access(pool=free).named("surface_tspan5_access"),
    Access(pool=held).named("bound_tspan5_access"),
    synthesis(free, 0 * U / T, source="Optional surface TSPAN5 arrival."),
    degradation(free, 0.05 / T, source="Borrow TSPAN15 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, internal)}
