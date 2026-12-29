"""CPX-1804. Assemble muscle alpha7X2 with folded beta1.

Use l05_alpha7_laminin's X2 choice and PMC3085436 beta1 ordering.
Borrow alpha11 assembly with no splice-specific export preference.
Place one folded chain of each class in the ER instead of supplying
surface dimers. Track dimer through coat loading, release and delivery.
At fixed alpha7 vary beta1, comparing laminin-211 retention with ART1
marking. Ligand dissociation recovers receptor for modification. Count
one ITGA7 and ITGB1 in every downstream ligand or ADP-ribose state.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_art1 import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_itga11_export import CollagenReceptorAssembly, beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


alpha, dimer, loaded, outbound, golgi = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_itga7", "er_itga7_itgb1", "copii_itga7_itgb1", "outbound_itga7_itgb1", "golgi_itga7_itgb1",
))
parts: tuple[Component, ...] = (
    CollagenReceptorAssembly(alpha=alpha, beta=beta, dimer=dimer).named("itga7_pairing"),
    Budding(cargo=dimer, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("itga7_export"),
    SurfaceDelivery(arrived=golgi, exposed=receptor).named("itga7_delivery"),
    Access(pool=alpha).named("er_itga7_access"),
    synthesis(alpha, 0 * U / T, source="Optional folded alpha7 pulse."),
    degradation(alpha, 0.05 / T, source="Borrow 20 T unpaired alpha11 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
