"""Reactome R-HSA-9759522. Compare p120 recruitment at matched
CDH11 delivery across shedding contexts. Track ectodomain and
membrane remnant separately from splice variants. Each cut gives
one of each. Neither fragment can re-enter intact junction assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_cdh11_core import surface
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinShedding(Component):
    source = (
        "PMC4449585 supports ADAM10 dependence in a human epithelial "
        "cell line but not primary human fibroblasts. Use this conditional "
        "human branch only, without assigning the candidate ADAM19 or "
        "ADAM33 activities. Default off. For susceptible unoccupied "
        "cadherin borrow NOTCH1 surface cleavage at 1/(U T), assuming "
        "brief occupancy and buffered water. Other sheddases unresolved."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    cleavage = parameter(0 / (U * T), nonnegative=True)
    shed = cycle(rate=cleavage * enzyme * intact,
                 per_cycle=[move(1, intact, remnant), form(1, fragment)], publish_extent=True)


soluble = cell.stock(cytosol, "cdh11_shed_ectodomain", U)
stub = cell.stock(cytosol, "cdh11_surface_ctf1", U)
route = CadherinShedding(enzyme=adam10, intact=surface, fragment=soluble, remnant=stub)
parts: tuple[Component, ...] = (route, Access(pool=surface).named("cdh11_surface_access"))
start: dict[Stock, Quantity] = {soluble: 0 * U, stub: 0 * U}
