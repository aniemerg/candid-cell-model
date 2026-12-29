"""P42765 267312 (GO:0003988, IDA), HMDBP00031 mitochondrial
3-ketoacyl-CoA thiolase. Select a C8 substrate from the existing
ECHS1/HSD17B10 route. Resolve the thiolytic direction during oxidation,
not hydrolysis. Keep the shortened C6 thioester separate from acyl-ACP.
Two CoA moieties enter and leave each event. Citrate synthesis releases
one of them back to the free pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import coa, acetyl_coa
from runs.contributions.l10_hsd17b10 import keto
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MediumChainThiolysis(Component):
    source = (
        "P42765. Assume dilute substrates, one active unit turning over "
        "0.5 U/T at unit inputs, matching the citrate synthase scale. "
        "Compare withdrawal of this route at fixed pyruvate supply."
    )
    enzyme: Stock = reads_amount(U)
    c8: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    c6: Stock = reads_amount(U)
    c2: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * c8 * free,
                   per_cycle=[spend(1, c8), spend(1, free), form(1, c6), form(1, c2)],
                   publish_extent=True)


active = cell.stock(matrix, "active_acaa2", U)
hexanoyl = cell.stock(matrix, "hexanoyl_coa", U)
reaction = MediumChainThiolysis(enzyme=active, c8=keto, free=coa, c6=hexanoyl, c2=acetyl_coa)
supply = synthesis(active, 0.1 * U / T, source="Assume steady matrix delivery at unit capacity.")
loss = degradation(active, 0.1 / T, source="Borrow illustrative HSD17B10 lifetime of 10 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, hexanoyl: 0 * U}
