"""CPX-1821 assigns one ITGAV and one ITGB8. In a coexpressing
pulse include the alternative ITGB5 partner from l02_vtn_uptake.
Transfer assembly before export from beta1 integrins (PMC3085436)
to these two receptors. Use mature chains with permissive ER calcium.
Compare vitronectin occupancy and endosomal cargo across ITGB8 at
fixed ITGAV, ITGB5 and coat. Replace preassembled surface pulses.

Count one alpha and corresponding beta per pair from assembly through
ligand occupancy and beta5 internalization. Vitronectin release frees
the existing surface pair. No subunit exchange after export. Only
loaded retains coat.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_vtn_uptake import receptor as five
from runs.contributions.l05_avb8 import receptor as eight
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_itga11_export import CollagenReceptorAssembly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaVPairing(CollagenReceptorAssembly):
    source = "Assume stable pairing at 1/(U T) for both beta alternatives with standard COPII delivery."


alpha = cell.stock(cytosol, "er_itgav", U)
parts: tuple[Component, ...] = (Access(pool=alpha).named("er_itgav_access"),)
start: dict[Stock, Quantity] = {alpha: 0 * U}
for label, receptor in (("itgb8", eight), ("itgb5", five)):
    beta = cell.stock(cytosol, "er_" + label, U)
    dimer, loaded, transit, golgi = stages = tuple(
        cell.stock(cytosol, stage + "_itgav_" + label, U)
        for stage in ("er", "copii", "outbound", "golgi")
    )
    parts += (
        AlphaVPairing(alpha=alpha, beta=beta, dimer=dimer).named("itgav_pair_" + label),
        Budding(cargo=dimer, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named("itgav_exit_" + label),
        SurfaceDelivery(arrived=golgi, exposed=receptor).named("itgav_arrival_" + label),
    )
    start.update({s: 0 * U for s in (beta, *stages)})
