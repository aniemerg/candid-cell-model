"""Q9Y5S2, PMID 21949762 links MRCK kinases to myosin light-chain
phosphorylation. PMID 21240187 motivates active CDC42-dependent
localization. Transfer that recruitment logic to a conditional cortical
myosin II comparison with a smooth-type regulatory light chain. Track
one serine equivalent as in l02_mypt1. No contractile force inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_mypt1 import plain, modified
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_fgd5 import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalKinase(Component):
    source = (
        "Assume rapid dilute recruitment without appreciable depletion "
        "of CDC42-GTP, half-localized at 1 U. Match MYPT1-PP1 1/T reset "
        "at unit kinase, CDC42 and ATP. Donor unsaturated, protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(2 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * plain * atp * signal / (half + signal),
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_mrck_beta", U)
reaction = CorticalKinase(enzyme=active, signal=gtp, plain=plain, marked=modified, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional active kinase pulse with MYPT1 and CDC42."),
    degradation(active, 0.1 / T, source="Borrow 10 T FGD5 lifetime."),
)
# Plain plus modified stays fixed. MYPT1 reset releases the transferred Pi.
start: dict[Stock, Quantity] = {active: 0 * U}
