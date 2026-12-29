"""R-HSA-6787594. PMID 10529209, human mitochondrial Lys tRNA in
vitro, supports cloverleaf formation upon A9 methylation. PMID 25925575
and doi:10.1038/s41594-021-00637-y distinguish the TRMT10C–SDR5C1
methylation subcomplex from PRORP cleavage. Assume a processed RNA
pulse with A9 modification before PUS1, not an obligatory order.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l04_pus1 import precursor
from runs.contributions.l10_hsd17b10 import active as sdr5c1
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PurineNine(Component):
    source = (
        "Treat one active SDR5C1 equivalent as a tetramer supporting "
        "one productive TRMT10C binding unit. Approximate rapid complex "
        "abundance by E*H/(K+E+H), bounded by each partner. Assume "
        "oxidation remains accessible. Choose K=1 U and METTL8-like "
        "1 U/T at unit complex, RNA and SAM. No net NAD use."
    )
    enzyme: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    affinity = parameter(1 * U, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    methylate = cycle(
        rate=activity * enzyme * partner / (affinity + enzyme + partner) * unmarked * donor,
        per_cycle=[spend(1, unmarked), spend(1, donor), form(1, folded), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(matrix, "competent_trmt10c", U)
unmarked = cell.stock(matrix, "mt_lys_before_m1a9", U)
writer = PurineNine(enzyme=active, partner=sdr5c1, donor=sam, product=sah,
                    unmarked=unmarked, folded=precursor).named("lys_trmt10c")
parts: tuple[Component, ...] = (
    writer,
    synthesis(active, 0.1 * U / T, source="Balance unit TRMT10C delivery."),
    degradation(active, 0.1 / T, source="Borrow SDR5C1 mean life of 10 T."),
)
# Vary TRMT10C at fixed unit RNA input. Each SAH produced by this
# route accounts for one new PUS1 substrate destined for KARS1.
start: dict[Stock, Quantity] = {active: 1 * U, unmarked: 0 * U}
