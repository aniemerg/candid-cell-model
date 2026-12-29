"""PMID 18287528. Joint loss of SURF4 and ERGIC-53 partially
redistributed COPI toward cytosol in cultured cells. Model redundant
support for coat availability. Do not assume direct stoichiometric
binding, an obligatory receptor dimer or a forward secretion block.
Use accessible free pools as proxies for receptor cycling, including
unloaded ERGIC-53 in ERGIC. Buffer p25 and other retention factors.

Compare ERp44 and MAN1B1 retrieval as both receptors become scarce.
Add dispersed coat to available and loaded COPI when counting total
capacity. The shared ARF1 gate still controls cargo packaging.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_lman1 import active, empty
from runs.contributions.l11_copi import free
from runs.contributions.l11_sar1b import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoatDistribution(Component):
    source = (
        "Assume 2 T drift and matching basal recovery, leaving half "
        "of unloaded coat accessible without either receptor. Add "
        "up to 1.6/T recovery (COPI uncoating scale) at saturating "
        "receptor, with assumed 0.5 U combined midpoint."
    )
    surf: Stock = reads_amount(U)
    lectin: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    dispersed: Stock = reads_amount(U)
    drift = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    supported = parameter(1.6 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    _receptors = surf + lectin + returning
    disperse = flow(source=accessible, target=dispersed, rate=drift * accessible)
    recover = flow(source=dispersed, target=accessible,
                   rate=(basal + supported * _receptors / (half + _receptors)) * dispersed,
                   publish_total=True)


dispersed = cell.stock(cytosol, "copi_dispersed_capacity", U)
parts: tuple[Component, ...] = (
    CoatDistribution(surf=site, lectin=active, returning=empty, accessible=free, dispersed=dispersed),
)
start: dict[Stock, Quantity] = {dispersed: 0 * U}
