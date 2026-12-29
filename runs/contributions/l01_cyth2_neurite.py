"""CCDC120-dependent CYTH2 transport and local ARF6 exchange.

PMID 25326380 supports neuritic transport and Arf6 activation in
differentiating N1E-115 cells. Transfer the direction to a human
neuronal scenario. Assume neuritic vesicles feed the ACAP2-accessible
pool. Draw only mobile CCDC120, never the CEP170/ninein assembly.
Bound CYTH2 leaves the free loss route by assumption.

Compare ACAP2 reset and Golgi exchange at fixed CYTH2 with variable
adaptor. Transit and local each hold one CCDC120 and CYTH2. Each
ARF6 gains a bound GTP and gives back GDP on activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cyth2 import free, gtp, gdp
from runs.contributions.l12_acap2 import mobile, internal
from runs.contributions.l12_ccdc120 import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuriteExchange(Component):
    source = (
        "Borrow ACAP2 1 T capture at unit partner and 2 T residence. "
        "Assume 1 T outward delivery with buffered motor capacity and "
        "rapid return upon release. Match Golgi unit exchange at "
        "1 U nucleotide and 1 U ARF6-GDP."
    )
    carrier: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    transit: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=binding * carrier * gef, per_cycle=[move(1, gef, transit), spend(1, carrier)])
    arrive = flow(source=transit, target=local, rate=delivery * transit)
    leave = cycle(rate=release * local, per_cycle=[move(1, local, gef), form(1, carrier)])
    activate = cycle(rate=exchange * local * resting * gtp,
                     per_cycle=[move(1, resting, activated), move(1, gtp, gdp)], publish_extent=True)


transit = cell.stock(cytosol, "ccdc120_cyth2_in_transit", U)
local = cell.stock(cytosol, "neurite_ccdc120_cyth2", U)
parts: tuple[Component, ...] = (
    NeuriteExchange(carrier=adaptor, gef=free, transit=transit, local=local,
                    resting=mobile, activated=internal, gtp=gtp, gdp=gdp),
    Access(pool=adaptor).named("mobile_ccdc120_access"),
)
start: dict[Stock, Quantity] = {transit: 0 * U, local: 0 * U}
