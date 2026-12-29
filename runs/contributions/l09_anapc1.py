"""Q9H1A4. PMIDs 27114510 and 27509861, human APC/C
loop phosphorylation permits CDC20 association. Supply optional
intact APC/C with other sites already primed, one effective
APC1 phosphorylation remaining. This is a last-step proxy for
multisite activation. Shared l09_cdc27.ready already counts
competent complexes. Follow CDC20 allocation and cyclin turnover
as the CDK1-cyclin B pool declines. Total hepatocyte abundance
13500 copies (PMID 35579278) cannot specify mitotic priming.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_cdc27 import ready
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Apc1Licensing(Component):
    source = (
        "Assume permissive APC3 docking and CKS association. "
        "One ATP spent per remaining mark with phosphate retained "
        "on APC1 through CDC20 binding. Borrow 1 T activation at "
        "unit inputs to match coactivator capture. No reversal "
        "during this short post-envelope-breakdown window."
    )
    primed: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    expose = cycle(rate=transfer * primed * kinase * atp,
                   per_cycle=[move(1, primed, licensed), move(1, atp, adp)], publish_extent=True)


primed = cell.stock(cytosol, "apc_c_primed_apc1_loop", U)
parts: tuple[Component, ...] = (
    Apc1Licensing(primed=primed, kinase=pair, licensed=ready, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {primed: 0 * U}
