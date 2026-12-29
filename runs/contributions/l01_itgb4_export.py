"""CPX-1822, R-HSA-215997. Choose the basal epithelial laminin-332
cohort and compare plectin versus syndecan capture with limiting beta4.
Count one ITGA6 and ITGB4 through surface arrival, laminin release
and beta4 modifications. Loaded also retains one COPII unit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_hemidesmosome import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_itga11_export import CollagenReceptorAssembly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasalPair(CollagenReceptorAssembly):
    source = ("Transfer beta1 pre-Golgi pairing order (PMC3085436) to "
              "folded alpha6 and beta4. Borrow 1/(U T) encounter and "
              "effective COPII transit with permissive basal sorting.")


alpha, beta, dimer, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_itga6", "er_itgb4", "er_itga6_itgb4", "copii_itga6_itgb4",
        "outbound_itga6_itgb4", "golgi_itga6_itgb4",
    )
)
parts: tuple[Component, ...] = (
    BasalPair(alpha=alpha, beta=beta, dimer=dimer),
    Budding(cargo=dimer, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("itgb4_export"),
    SurfaceDelivery(arrived=golgi, exposed=receptor).named("itgb4_delivery"),
    *(part for chain, label in ((alpha, "itga6"), (beta, "itgb4")) for part in (
        Access(pool=chain).named("er_" + label + "_access"),
        synthesis(chain, 0 * U / T, source="Optional basal epithelial ER chain input."),
        degradation(chain, 0.05 / T, source="Borrow unpaired beta1 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
