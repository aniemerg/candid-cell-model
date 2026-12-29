"""A conditional competition between surface recycling and Golgi return.

Supply a generic endosomal membrane pulse with active Rab35. Compare
TBC1D10C activity on and off alongside the existing TBC1D10B. Sum
waiting, recycled and returned for the pulse. Only the recycling arm is
stimulated by active Rab35. Greater Golgi return on reduced recycling
would follow from the shared source assumption, not a measured direction.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share,
)
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arl5b import membrane
from runs.contributions.l11_tbc1d10b import active, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Rab35Partition(Component):
    source = (
        "R03 Q8IV04 rows 525638 (IMP), 898268 (IBA). PMID 18450757, "
        "in vitro Rab35 GAP activity and cellular transferrin recycling "
        "support Rab35-dependent exit. PMID 25795912 supports GARP at "
        "the trans-Golgi. Hypothesize one membrane pool eligible for both "
        "routes, without assigning a particular receptor to the Golgi. "
        "Borrow l11_tbc1d10b unit-input hydrolysis scale, equal transfer "
        "rates at unit regulators and ceilings matching both demands. "
        "Fusion machinery implicit. GDP remains on Rab after hydrolysis."
    )
    gap: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(1 / (U * T), nonnegative=True)
    retrieval = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    rab_access = share(gtp, capacity=limit * gtp, grant=proportional)
    sorting = share(waiting, capacity=limit * waiting, grant=proportional)
    reset = cycle(
        rate=turnover * gap * gtp, per_cycle=[move(1, gtp, gdp), form(1, phosphate)],
        publish_extent=True,
    )
    recycle = flow(source=waiting, target=surface, rate=recycling * gtp * waiting)
    return_membrane = flow(source=waiting, target=golgi, rate=retrieval * garp * waiting)


gap = cell.stock(cytosol, "endosomal_tbc1d10c", U)
waiting = cell.stock(cytosol, "rab35_sortable_membrane", U)
surface = cell.stock(cytosol, "rab35_recycled_membrane", U)
golgi = cell.stock(cytosol, "garp_returned_membrane", U)
traffic = Rab35Partition(
    gap=gap, gtp=active, gdp=inactive, phosphate=phosphate_c,
    garp=membrane, waiting=waiting, surface=surface, golgi=golgi,
)
supply = synthesis(gap, 0 * U / T, source="Additional TBC1D10C pulse without replenishment.")
loss = degradation(gap, 0.1 / T, source="Assume same 10 T lifetime as TBC1D10B.")
parts: tuple[Component, ...] = (traffic, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gap, waiting, surface, golgi)}
