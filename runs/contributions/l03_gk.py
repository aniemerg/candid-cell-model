"""Cytosolic human glycerol kinase P32189 RHEA:21644.

PMID 37021775 recombinant enzyme Km 5.022 micromolar glycerol and
0.767 mM ATP. Assume 1 mM per U of either solute. LIPE and PGP
supply glycerol. Return one sn-glycerol 3-phosphate to GPD1 or PGP
per ATP, so a completed GK/PGP cycle spends ATP without losing carbon.
No duplicate mitochondrial supply or matrix ATP consumption.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l01_lipe import glycerol
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycerolRecovery(Component):
    source = (
        "Assume buffered Mg and H+, independent saturation and "
        "a maximum of one transfer per T per active unit on the "
        "GPD1 timescale. Treat short pulses as forward only."
    )
    enzyme: Stock = reads_amount(U)
    glycerol: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=turnover * enzyme * glycerol / (0.005022 * U + glycerol) * atp / (0.767 * U + atp),
        per_cycle=[move(1, glycerol, product), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_glycerol_kinase", U)
route = GlycerolRecovery(enzyme=active, glycerol=glycerol, product=glycerol3p, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume effective supply maintains unit cytosolic GK."),
    degradation(active, 0.05 / T, source="Assume 20 T mean lifetime slow relative to phosphorylation."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
