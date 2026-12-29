"""MAR07741 P22570. Retain l06_fdxr forward reduction for
iron-sulfur maturation. Model the reverse of the FDX2 branch
only. PMID 7161267 supports reversible flavin redox chemistry,
not a measured human reverse rate. Buffer protons and retain
bound FAD. Distinguish the two sequential one-electron donors
from the single pyridine nucleotide.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l06_fdxr import fdxr, reduced, oxidized
from runs.contributions.l09_turnover import Access


class MatrixFerredoxinReturn(Component):
    source = (
        "PMC2900682 reports human FDX2 potential -342 ±5 mV. "
        "For orientation assume NADP+/NADPH -320 mV at pH 7 "
        "and 310 K, giving exp(2*22/26.7) about 5.2 for the "
        "return direction. Multiply l06_fdxr slope 0.5 by 5.2. "
        "Use the same linear carrier approximation, matching "
        "the redox ratio only near equal FDX2 forms. No claim "
        "of thermodynamic closure over the full concentration range."
    )
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    back = parameter(2.6 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=back * enzyme * carrier * acceptor,
                     per_cycle=[move(2, carrier, recycled), move(1, acceptor, product)],
                     publish_extent=True)


route = MatrixFerredoxinReturn(enzyme=fdxr, carrier=reduced, recycled=oxidized,
                               acceptor=nadp, product=nadph)
parts: tuple[Component, ...] = (
    route, Access(pool=reduced).named("fdx2_fusion_return_access"),
)
# At equal FDX2 input compare new ACO2 with and without return.
# Each NADPH recovered diverts one pair from cluster fusion while
# conserving total FDX2 and NADP(H) across this exchange.
start: dict[Stock, Quantity] = {}
