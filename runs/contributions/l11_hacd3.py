"""Matched C16 substrate comparison across two ER dehydratases.

Vary the HACD3 fraction at equal total active sites and compare the
two gross dehydration totals against the sum of residual enoyl and
TECR reduction extent. Omit independent enoyl input in this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l05_tecr import c16
from runs.contributions.l11_hacd4 import hydroxy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternativeDehydration(Component):
    source = (
        "Q9P035 PMID 18554506 human HACD3, 3-hydroxypalmitoyl-CoA "
        "at 37 C. Reported Km 49.5 micromolar gives 4.95 U at the "
        "HACD4 scale of 10 micromolar/U. Assume equal 1/T saturated "
        "turnovers to isolate affinity. Allow two substrate pools/T "
        "to cover the summed low-load slopes at one U each. Assume "
        "net dehydration, water buffered and shared ER access without "
        "obligate channeling. No extrapolation to longer chain lengths."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    half = parameter(4.95 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    dehydrate = flow(source=substrate, target=product,
                     rate=turnover * enzyme * substrate / (half + substrate), publish_total=True)


active = cell.stock(cytosol, "er_active_hacd3", U)
route = AlternativeDehydration(enzyme=active, substrate=hydroxy, product=c16)
supply = synthesis(active, 0 * U / T, source="Optional HACD3 pulse. Match HACD4 supply for steady comparisons.")
loss = degradation(active, 0.1 / T, source="Borrow HACD4 effective 10 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
