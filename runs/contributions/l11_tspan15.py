"""Compare N-cadherin access to beta-catenin and Notch processing at
fixed surface ADAM10 with and without TSPAN15. Count one protease
and one tetraspanin per occupied site. Track shed ectodomain and stub
separately as alternative CDH2 balances. Restrict to unengaged CDH2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cdon import cadherin
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TspanAllocation(Component):
    source = (
        "O95858 PMID 30463011 Notch regulation, Cell S009286742300733X "
        "ADAM10-TSPAN15 structure and N-cadherin shedding. Resolve "
        "allocation of surface enzyme after maturation. Assume rapid "
        "exchange with buffered alternative TspanC8 partners. Treat "
        "bound ADAM10 as CDH2-selective and protected from removal "
        "in this limiting case. Borrow CDH2 encounter 1/(U T), 2 T "
        "residence and unit-input cleavage 1/T. Buffer water. Use "
        "l05_mir449 for shared ADAM10 supply and free loss."
    )
    protease: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * partner * protease,
                    per_cycle=[move(1, protease, bound), spend(1, partner)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, protease), form(1, partner)])
    shed = cycle(rate=cleavage * bound * intact,
                 per_cycle=[move(1, intact, remnant), form(1, fragment)], publish_extent=True)


free, held, ectodomain, stub = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_tspan15", "surface_tspan15_adam10", "shed_cdh2", "cdh2_surface_stub",
    )
)
parts: tuple[Component, ...] = (
    TspanAllocation(protease=adam10, partner=free, bound=held, intact=cadherin,
                    fragment=ectodomain, remnant=stub),
    Access(pool=adam10).named("surface_adam10_access"),
    Access(pool=cadherin).named("surface_cdh2_access"),
    Access(pool=free).named("tspan15_access"),
    synthesis(free, 0 * U / T, source="Optional surface TSPAN15 supply."),
    degradation(free, 0.05 / T, source="Assume free lifetime as for surface ADAM10."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
