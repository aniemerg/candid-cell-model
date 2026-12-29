"""Human-GEM MAR02207 RHEA:44957 Q9BV79 PMID 12654921. MECR
accepts CoA thioesters in vitro. Leave the CoA branch disabled
unless a comparison specifically assumes in-cell access. Preserve
the distinct C8 ACP route and enzyme turnover in l06_mecr.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_acads import enoyl, shortened
from runs.contributions.l06_mecr import mecr, nadph, nadp
from runs.contributions.l09_turnover import Access


class CoaEnoylReduction(Component):
    source = (
        "Allow a fraction of dilute ACP-reference activity toward "
        "trans-2-hexenoyl-CoA. Assume low joint occupancy, buffered H+ "
        "and one NADPH per C6 reduction."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    fraction = parameter(0.0, within=(0, 1))
    reduce = cycle(rate=fraction * k * enzyme * substrate * donor,
                   per_cycle=[move(1, substrate, saturated), move(1, donor, spent)], publish_extent=True)


route = CoaEnoylReduction(enzyme=mecr, substrate=enoyl, saturated=shortened, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    route, Access(pool=enoyl).named("matrix_trans_c6_access"),
)
# Compare fraction 0 and 0.1 at fixed ACAD10 input. MCAD can
# reoxidize each returned C6 ester to give two ETF semiquinones.
start: dict[Stock, Quantity] = {}
