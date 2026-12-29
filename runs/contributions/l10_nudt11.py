"""Compare matched DIPP3alpha and beta cohorts in the same IP7 pulse.

Hold summed DIPP3 amount fixed and vary the beta fraction. Follow
PPIP5K2 substrate use and IP6K recycling. Each hydrolysis yields IP6
and one free phosphate. Other Nudix substrates are outside this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nudt4 import ip6, ip7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DippThreeBeta(Component):
    source = (
        "Q96G61 PMID 12105228 DIPP3beta Km 0.053 micromolar 5-IP7 "
        "at pH 7.2 and 37 C. Use l10_nudt10 scale 0.1 micromolar/U. "
        "Represent roughly twofold higher in vitro activity as a "
        "twofold maximum versus DIPP3alpha, an assumed interpretation. "
        "PMID 12121577 gives 4 micromolar, a distinct 40 U alternative."
    )
    enzyme: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    km = parameter(0.53 * U, within=(0.001, 1000))
    turnover = parameter(0.1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * seven / (km + seven),
                      per_cycle=[move(1, seven, six), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_nudt11", U)
reaction = DippThreeBeta(enzyme=active, seven=ip7, six=ip6, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Conditional DIPP3beta cohort."),
    degradation(active, 0.05 / T, source="Match DIPP3alpha 20 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
