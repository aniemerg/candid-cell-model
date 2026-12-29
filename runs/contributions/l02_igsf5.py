"""Q9NSI5 712558 (IEA). JAM4 binding and recruitment studies
PMC156145 support MAGI-1 as the scaffold. Do not assign direct
ZO-1 binding. Pool ER processing into export readiness and use
l11_copii transport and dispatch coefficients for this added cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionalMagi(Component):
    source = (
        "One junction-accessible JAM4 per MAGI1 binding equivalent. "
        "Assume permissive contact and stable proteins, with 1 T "
        "association at unit input and 2 T residence as in l02_tjp1. "
        "Free MAGI1 reports availability without assuming other ligands."
    )
    ligand: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * ligand * free,
                 per_cycle=[spend(1, ligand), spend(1, free), form(1, occupied)])
    leave = cycle(rate=off * occupied,
                  per_cycle=[spend(1, occupied), form(1, ligand), form(1, free)])


er, loaded, outbound, golgi, surface, occupied = (
    cell.stock(cytosol, "igsf5_" + stage, U)
    for stage in ("er", "copii", "outbound", "golgi", "surface", "magi1")
)
free = cell.stock(cytosol, "mobile_magi1", U)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("igsf5_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("igsf5_delivery")
route = JunctionalMagi(ligand=surface, free=free, occupied=occupied)
parts: tuple[Component, ...] = (export, delivery, route)
# Half a unit of available scaffold against a prospective unit cargo pulse.
start: dict[Stock, Quantity] = {
    free: 0.5 * U, er: 0 * U, loaded: 0 * U, outbound: 0 * U,
    golgi: 0 * U, surface: 0 * U, occupied: 0 * U,
}
