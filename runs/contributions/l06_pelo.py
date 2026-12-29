"""Supply a distinct non-stop 80S cohort with PELO and HBS1L-GDP.
Compare ABCE1 availability and follow free PELO rebound versus earlier
HBS1L release. Each successful cycle spends one GTP and recovers one
GDP plus the phosphate from l06_abce1. Ordinary translation is untouched.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_abce1 import initial, pelo, spent
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NonstopRecognition(Component):
    source = (
        "Reactome 99 R-HSA-9954730. One PELO:HBS1L-1:GTP unit recognizes "
        "one terminally stalled ribosome. Pool nucleotide exchange with "
        "productive pair assembly. Assume one T per encounter at unit "
        "stocks, 2/T free factor access including loss. GDP travels with "
        "HBS1L at the supply and retirement boundary. No collision or "
        "ribosome ubiquitination is assumed."
    )
    substrate: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    partners = share(partner, capacity=ceiling * partner, grant=proportional)
    factors = share(factor, capacity=ceiling * factor, grant=proportional)
    load = cycle(rate=exchange * partner * factor * donor,
                 per_cycle=[move(1, factor, ready), spend(1, partner), move(1, donor, displaced)])
    recognize = cycle(rate=binding * ready * substrate,
                      per_cycle=[move(1, substrate, bound), spend(1, ready)], publish_extent=True)


nonstop = cell.stock(cytosol, "nonstop_80s", U)
ready = cell.stock(cytosol, "pelo_hbs1l1_gtp", U)
capture = NonstopRecognition(substrate=nonstop, partner=pelo, factor=spent,
                             ready=ready, bound=initial, donor=gtp, displaced=gdp)
parts: tuple[Component, ...] = (capture, *(
    process for stock in (pelo, spent) for process in (
        synthesis(stock, 0 * U / T, source="Optional free factor input only."),
        degradation(stock, 0.05 / T, source="Assume free factor lifetime 20 T like ABCE1."),
    )
))
start: dict[Stock, Quantity] = {nonstop: 0 * U, ready: 0 * U}
