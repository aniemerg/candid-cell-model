"""R-HSA-1912386. PMIDs 18628966 and 19567869 support
ligand-independent ITCH and NUMB sorting. Select p72 NUMB as
a proxy and assume access by the existing ITCH cohort. Use a
ligand-free scenario only, with l05_mir449 cleavage and DTX4
contact off. Compare CDH1 uptake and arrestin sorting at equal
NUMB and ITCH. One receptor and NUMB in each intermediate,
ITCH from docking through entry, Ub from charging onward.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_arrdc1 import itch, sorted_pool, ArrestinContact
from runs.contributions.l09_dtx4 import surface, loaded, idle, gdp, phosphate_c
from runs.contributions.l09_lnx1 import numb
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NumbContact(ArrestinContact):
    source = (
        "Enable NUMB binding at 1/(U T) without ligand. Default "
        "off for saturating Delta. Assume subsequent ITCH binding "
        "at 1/(U T) and escape from either contact at 0.5/T."
    )


class NumbSorting(Component):
    source = (
        "Use surrogate UBE2D loading at 1/(U T), ITCH transfer "
        "at 1/T, then one dynamin GTP per internalization at "
        "1/(U T) as for DTX4. Both adaptors return. Share the "
        "sorted receptor with ARRDC1, retaining one effective tag."
    )
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    sorted_pool: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=loading * held * donor,
                 per_cycle=[move(1, held, thioester), move(1, donor, spent)])
    tag = cycle(rate=transfer * thioester, per_cycle=[move(1, thioester, marked)])
    enter = cycle(rate=transit * motor * marked,
                  per_cycle=[move(1, marked, sorted_pool), move(1, motor, idle),
                             form(1, gdp), form(1, pi), form(1, ligase), form(1, adaptor)],
                  publish_extent=True)


pair, held, thioester, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_numb_notch1", "surface_itch_numb_notch1", "surface_ub_itch_numb_notch1",
    "surface_itch_numb_ub_notch1",
))
parts: tuple[Component, ...] = (
    NumbContact(inhibitor=numb, partner=surface, bound=pair,
                association=0 / (U * T)).named("numb_notch1"),
    NumbContact(inhibitor=itch, partner=pair, bound=held).named("itch_numb_notch1"),
    NumbSorting(held=held, donor=charged, spent=e2, thioester=thioester, marked=marked,
                motor=loaded, idle=idle, gdp=gdp, pi=phosphate_c, sorted_pool=sorted_pool,
                ligase=itch, adaptor=numb),
    Access(pool=pair).named("numb_notch1_access"),
    Access(pool=held).named("itch_numb_notch1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
