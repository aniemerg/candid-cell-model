"""Q9UKX5 and PMID 11518510 identify the collagen receptor.
PMC3085436 supports assembly of beta1 integrins before Golgi
traffic. Transfer this ordering to alpha11 with permissive ER
calcium and already folded chains. Replace a preloaded surface
heterodimer with one of each ER chain. At limiting beta1 compare
talin recruitment, collagen capture and competing COPII delivery.
Count one of each chain from dimer through surface adhesion and
one coat unit in loaded only. No liver copy-number calibration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_itga11 import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollagenReceptorAssembly(Component):
    source = (
        "Assume stable 1:1 pairing during export with 1/(U T) "
        "association as for ICAP1 encounter. Use generic COPII "
        "transit and lump maturation into surface delivery."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=on * alpha * beta, per_cycle=[move(1, alpha, dimer), spend(1, beta)],
                 publish_extent=True)


alpha, beta, dimer, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_itga11", "er_itgb1", "er_itga11_itgb1", "copii_itga11_itgb1",
        "outbound_itga11_itgb1", "golgi_itga11_itgb1",
    )
)
parts: tuple[Component, ...] = (
    CollagenReceptorAssembly(alpha=alpha, beta=beta, dimer=dimer),
    Budding(cargo=dimer, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("itga11_export"),
    SurfaceDelivery(arrived=golgi, exposed=receptor).named("itga11_delivery"),
    Access(pool=alpha).named("er_itga11_access"),
    Access(pool=beta).named("er_itgb1_access"),
    synthesis(alpha, 0 * U / T, source="Optional mesenchymal ER alpha11 supply."),
    synthesis(beta, 0 * U / T, source="Optional folded ER integrin beta1 supply."),
    degradation(alpha, 0.05 / T, source="Assume unpaired ER lifetime 20 T."),
    degradation(beta, 0.05 / T, source="Match unpaired alpha11 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_itga11 = measured_lifetime("ITGA11", alpha)
parts = life_itga11.renew(parts)
start.update(life_itga11.start)
