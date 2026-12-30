"""CPX-1798. Supply alpha1beta1 through the shared beta1 export route.

Use a folded ITGA1 and one common ITGB1 per receptor. Transfer prior
ER pairing from beta1 integrins (PMC3085436) before COPII capture.
Replace preloaded l02_col16a1 receptor input by this cohort. Compare
type XVI adhesion and alpha11 collagen capture at matched beta1 and
varying alpha1. Count each dimer through Golgi and downstream surface
states once in both chain totals. Include one coat while loaded only.
Ligand release restores the talin-bound dimer in l02_col16a1.

Hepatocyte EV2 totals and turnover supplied with CPX-1798 do not
identify folded unpaired chains in this short ER export comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col16a1 import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_itga11_export import CollagenReceptorAssembly, beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


alpha, dimer, loaded, outbound, golgi = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_itga1", "er_itga1_itgb1", "copii_itga1_itgb1", "outbound_itga1_itgb1", "golgi_itga1_itgb1",
))
parts: tuple[Component, ...] = (
    CollagenReceptorAssembly(alpha=alpha, beta=beta, dimer=dimer).named("itga1_pairing"),
    Budding(cargo=dimer, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("itga1_export"),
    SurfaceDelivery(arrived=golgi, exposed=receptor).named("itga1_delivery"),
    Access(pool=alpha).named("er_itga1_access"),
    synthesis(alpha, 0 * U / T, source="Optional folded alpha1 pulse."),
    degradation(alpha, 0.05 / T, source="Borrow 20 T unpaired alpha11 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_itga1 = measured_lifetime("ITGA1", alpha)
parts = life_itga1.renew(parts)
start.update(life_itga1.start)
