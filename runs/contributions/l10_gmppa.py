"""Compare GMDS demand and GMPPB GTP use with product capture on
and off. Existing PMM2 feeds mannose 1-P to the active complex in
l12_mpi. Include inhibited units in enzyme totals, and their ligand
in the GDP-mannose balance. Bound sugar donor is unavailable to GMDS.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gmds import mannose
from runs.contributions.l12_mpi import activator, one, gtp, ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MannoseProductFeedback(Component):
    source = (
        "Human-GEM MAR04387. Human complex DOI 10.1038/s41594-021-00591-9 "
        "shows GDP-Man sensing by noncatalytic GMPPA with inhibition of "
        "GMPPB. Count four independent effective units per A4B8 "
        "complex, each with one regulatory and two catalytic chains. "
        "Assume full inhibition of the local pair on binding, "
        "1 U midpoint, 1 T dwell and protection during occupancy. "
        "Only free complex has turnover through l12_mpi."
    )
    available: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=association * available * product,
        per_cycle=[move(1, available, inhibited), spend(1, product)], publish_extent=True,
    )
    release = cycle(
        rate=dissociation * inhibited,
        per_cycle=[move(1, inhibited, available), form(1, product)], publish_extent=True,
    )


class SensorAssembly(Component):
    source = (
        "PMID 33986552. At fixed extra GMPPB input vary GMPPA supply. "
        "Assume rapid higher assembly after pairing four GMPPA with "
        "eight GMPPB. Use matched chain sets, 1 T pairing at unit "
        "partner and stable incorporation. Assume unsensed GMPPB "
        "has double the 1/(U² T) dilute coefficient per catalytic "
        "pair, ignoring minor GDP-glucose synthesis. Closed precursor "
        "pulse supplements l12_mpi basal intact complex delivery."
    )
    sensors: Stock = reads_amount(U)
    catalysts: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    mannose1: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(8 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=pairing * sensors * catalysts,
                     per_cycle=[spend(1, sensors), spend(1, catalysts), form(4, assembled)],
                     publish_extent=True)
    charge = cycle(rate=activity * catalysts * mannose1 * gtp,
                   per_cycle=[move(1, mannose1, product), spend(1, gtp), form(1, ppi)],
                   publish_extent=True)


sensors = cell.stock(cytosol, "gmppa_four_chain_sets", U)
catalysts = cell.stock(cytosol, "gmppb_eight_chain_sets", U)
held = cell.stock(cytosol, "gmppa_gmppb_bound_gdp_mannose", U)
route = MannoseProductFeedback(available=activator, product=mannose, inhibited=held)
parts: tuple[Component, ...] = (
    route, Access(pool=activator).named("gmppb_access"),
    SensorAssembly(sensors=sensors, catalysts=catalysts, assembled=activator,
                   mannose1=one, gtp=gtp, product=mannose, ppi=ppi),
)
start: dict[Stock, Quantity] = {held: 0 * U, sensors: 0 * U, catalysts: 0 * U}
