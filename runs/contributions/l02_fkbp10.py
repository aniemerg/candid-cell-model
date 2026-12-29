"""ER luminal procollagen I equivalents, indexed as in l03_collagen_iv.

Q96AY3 GO:0005788 (IEA 599535), GO:0006457 (IBA 887674).
PMC4140464, mouse fibroblast observations and comparison with human
fibroblasts suggest at most a modest secretion delay. Include substantial
independent maturation. This is not a model of collagen crosslink quality.
PMC6400576 procollagen imaging supports COPII involvement without
requiring large carriers. Borrow l11_copii effective transport slots.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ProcollagenReadiness(Component):
    source = (
        "Assume a minor FKBP65-sensitive contribution to net trimer "
        "maturation (0.1/T added at 1 U over 1/T background). Includes "
        "chaperoning without resolving individual proline bonds. Borrow "
        "l03_collagen_iv dispatch of 0.5/T. All estimates synthetic."
    )
    enzyme: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    baseline = parameter(1 / T, nonnegative=True)
    assistance = parameter(0.1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    mature = flow(source=immature, target=ready, rate=(baseline + assistance * enzyme) * immature)
    deliver = flow(source=golgi, target=secreted, rate=transit * golgi, publish_total=True)


enzyme = cell.stock(cytosol, "er_luminal_fkbp10", U)
immature, ready, loaded, outbound, golgi, secreted = (
    cell.stock(cytosol, "procollagen_i_" + stage, U)
    for stage in ("immature", "ready", "loaded", "outbound", "golgi", "secreted")
)
processing = ProcollagenReadiness(enzyme=enzyme, immature=immature, ready=ready,
                                  golgi=golgi, secreted=secreted)
transport = coat.Budding(cargo=ready, capacity=coat.free, loaded=loaded,
                         outbound=outbound, arrived=golgi).named("procollagen_i_export")
supply = synthesis(enzyme, 0.1 * U / T, source="Assume balanced ER delivery at 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Assume slow turnover over a short secretion pulse.")
parts: tuple[Component, ...] = (processing, transport, supply, loss)
# Only the added procollagen pulse begins absent.
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, immature: 0 * U, ready: 0 * U, loaded: 0 * U,
    outbound: 0 * U, golgi: 0 * U, secreted: 0 * U,
}
