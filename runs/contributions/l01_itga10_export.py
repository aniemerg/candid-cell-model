"""CPX-1817, PMID 9685391. Optional cartilage cohort with folded
alpha10. Borrow pre-Golgi pairing order from beta1 work (PMC3085436).
Compare type II collagen capture and alpha11 delivery with limited
ER beta1. Count one of each chain from assembly through either order
of talin and collagen binding. Ligand release preserves the surface
heterodimer. Only loaded retains one COPII unit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_itga10 import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_itga11_export import CollagenReceptorAssembly, beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


alpha, dimer, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_itga10", "er_itga10_itgb1", "copii_itga10_itgb1",
        "outbound_itga10_itgb1", "golgi_itga10_itgb1",
    )
)
# Match alpha11 1/(U T) pairing and effective COPII and maturation rates.
parts: tuple[Component, ...] = (
    CollagenReceptorAssembly(alpha=alpha, beta=beta, dimer=dimer).named("itga10_pairing"),
    Budding(cargo=dimer, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("itga10_export"),
    SurfaceDelivery(arrived=golgi, exposed=receptor).named("itga10_delivery"),
    Access(pool=alpha).named("er_itga10_access"),
    synthesis(alpha, 0 * U / T, source="Optional folded chondrocyte alpha10 input."),
    degradation(alpha, 0.05 / T, source="Match unpaired beta1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
