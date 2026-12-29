"""Reversible apical diversion of existing PARD6G–PRKCI units.

PAR3-bound junction + free partners + apical conserves partner supply.
Competition uses the existing SCRIB-dependent partner allocation and
therefore also changes the opportunity for mobile PAR3 to bind cortex.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_polarity import partners
from runs.contributions.l11_fgd5 import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalPartition(Component):
    source = (
        "Q9BYG4 rows 663191-2 (IPI, PRKCI and CDC42). PMC6703713, "
        "Drosophila epithelial Cdc42-dependent apical Par6-aPKC recruitment. "
        "Borrow direction only. Assume free CDC42-GTP permits transfer "
        "to a stable apical anchor and dissociates promptly. This is "
        "distinct from CDC42 retained by junctional PAR3 in l11_fgd5. "
        "Assume competing destinations for intact PARD6G-PRKCI. Match "
        "l02_polarity 1 T recruitment at 1 U signal and 2 T residence."
    )
    signal: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    dock = flow(
        source=available, target=anchored, rate=recruitment * signal * available,
        publish_total=True,
    )
    release = flow(source=anchored, target=available, rate=escape * anchored)


apical = cell.stock(cytosol, "apical_pard6g_prkci", U)
partition = ApicalPartition(signal=gtp, available=partners, anchored=apical)
parts: tuple[Component, ...] = (partition,)
# Follow only the optional partner pulse already owned by l02_polarity.
start: dict[Stock, Quantity] = {apical: 0 * U}
