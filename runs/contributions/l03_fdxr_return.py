"""MAR07741 P22570. Retain l06_fdxr forward reduction for
iron-sulfur maturation. Model the reverse of the FDX2 branch
only. PMID 7161267 supports reversible flavin redox chemistry,
not a measured human reverse rate. Buffer protons and retain
bound FAD. Two reduced FDX2 return their electrons to the FAD
form and leave FDXR:FADH2 (R-HSA-2395502). l06_fdxr then
releases that hydride to NADP+, so the single pyridine
nucleotide is no longer touched here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_fdxr import charged, fdxr, reduced, oxidized
from runs.contributions.l09_turnover import Access


class MatrixFerredoxinReturn(Component):
    source = (
        "PMC2900682 reports human FDX2 potential -342 ±5 mV. "
        "Borrow the bovine adrenodoxin reductase FAD midpoint "
        "near -291 mV used in l06_fdxr. Two electrons at 310 K "
        "give exp(2*51/26.7) about 45.6 for return to the "
        "flavin. Multiply l06_fdxr transfer 0.667 by 45.6. "
        "With its hydride ratio 8.8 the whole route keeps the "
        "earlier 5.2 toward NADPH. Use the same linear carrier "
        "approximation, matching the redox ratio only near "
        "equal FDX2 forms. No claim of thermodynamic closure "
        "over the full concentration range, and the l06_fdxr "
        "grant ceiling on the FAD form caps fast return."
    )
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    back = parameter(30.4 / (U * T), nonnegative=True)
    exchange = cycle(rate=back * enzyme * carrier,
                     per_cycle=[move(2, carrier, recycled), move(1, enzyme, charged)],
                     publish_extent=True)


route = MatrixFerredoxinReturn(enzyme=fdxr, carrier=reduced, recycled=oxidized, charged=charged)
parts: tuple[Component, ...] = (
    route, Access(pool=reduced).named("fdx2_fusion_return_access"),
)
# At equal FDX2 input compare new ACO2 with and without return.
# Each returned pair diverts one pair from cluster fusion while
# conserving total FDX2 and total FDXR across this exchange. The
# NADPH is recovered only when l06_fdxr discharges the flavin.
start: dict[Stock, Quantity] = {}
