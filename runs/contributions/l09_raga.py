"""R-HSA-8938829, PMID 25936802. Follow the nutrient-limited
RagA cohort only. Interpret the shared Rag A/B pool as RagA and
the UBE2D pool as D3-compatible when enabling this branch. GDP
travels with each sequestered client. Bound ligase is unavailable
to Rheb, while GDP-RagA cannot reload through l06_gator.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gator import gdp
from runs.contributions.l09_rnf152 import ligase, charged, e2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RagCapture(Component):
    source = (
        "Assume reversible capture before donor engagement with "
        "1/(U T) encounter and 2 T residence. Restrict access to "
        "the RagA comparison. Return one E2 after the first 1 T "
        "transfer. Retain the primed client on RNF152 for extension."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    eligible = parameter(0, within=(0, 1))
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=eligible * binding * enzyme * client,
                 per_cycle=[move(1, client, pair), spend(1, enzyme)])
    escape = cycle(rate=release * pair, per_cycle=[move(1, pair, client), form(1, enzyme)])
    dock = cycle(rate=binding * pair * donor, per_cycle=[move(1, pair, bound), spend(1, donor)])
    mark = cycle(rate=transfer * bound, per_cycle=[move(1, bound, primed), form(1, idle)])


pair, bound, primed = (
    cell.stock(cytosol, "rnf152_raga_gdp_" + state, U)
    for state in ("captured", "ube2d_ub", "monoub")
)
route = RagCapture(enzyme=ligase, client=gdp, pair=pair, donor=charged, bound=bound,
                   primed=primed, idle=e2)
parts: tuple[Component, ...] = (
    route,
    Access(pool=gdp).named("rag_ab_gdp_access"),
    Access(pool=ligase).named("rnf152_access"),
    Access(pool=pair).named("rnf152_raga_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, bound, primed)}
