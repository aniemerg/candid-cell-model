"""Human-GEM MAR04030 RHEA:25240. Reverse l03_nme6.recover
for a high-CTP, ADP-rich matrix pulse. Count only RCC1L-associated
NME6 as in PMIDs 37439264 and 37770567. Monomer measurements
(PMID 34789336) do not justify assigning free NME6 activity.
Keep the mitochondrial IMS NME4 sites separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_nme6 import active, cdp, ctp_m, adp_m, atp_m


class MatrixCTPReturn(Component):
    source = (
        "Borrow forward NME6 dilute rate at equal input pools. "
        "Assume unit apparent equilibrium before allocation, buffered "
        "Mg and negligible occupancy of phosphorylated sites."
    )
    enzyme: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    cdp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=k * enzyme * ctp * adp,
                     per_cycle=[move(1, ctp, cdp), move(1, adp, atp)], publish_extent=True)


route = MatrixCTPReturn(enzyme=active, ctp=ctp_m, cdp=cdp, adp=adp_m, atp=atp_m)
parts: tuple[Component, ...] = (route,)
# Vary ADP at equal SLC25A36 influx. Each net CDP formed diverts
# a CTP from TRNT1 and restores one ATP. Both nucleotide sums
# and their combined number of terminal phosphates remain fixed.
start: dict[Stock, Quantity] = {}
