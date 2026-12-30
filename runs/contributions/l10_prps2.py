"""Optional PRPS2 capacity at the common PRPP branch.

Compare HPRT1 and NAMPT use at equal ATP and ribose-5-P inputs with
and without PRPS2. One R5P enters PRPP with both terminal phosphates
from ATP. AMP remains in the common adenylate balance. Keep active
PRPS1 and its separate ADP regulation in l01_rbks and l10_rpia.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_adprm import r5p
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrpsTwo(Component):
    source = (
        "P11908 RHEA:15609. PMID 8387514 characterizes separate "
        "recombinant human isoforms. Use PRPS2 apparent Km annotated "
        "to PMID 40295500, ATP 317.5 and R5P 36.6 micromolar. Assume "
        "100 micromolar/U locally, independent saturation, buffered Mg, "
        "rapid nuclear access and no mixed assemblies. Borrow PRPS1's "
        "1 U phosphate gate with 1/T assumed maximal turnover per site. "
        "Ignore nucleotide inhibition in the low-inhibitor limit."
    )
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * enzyme * pi / (1 * U + pi) * atp / (3.175 * U + atp)
    activate = cycle(rate=_rate * sugar / (0.366 * U + sugar),
                     per_cycle=[move(1, sugar, product), move(1, atp, amp)],
                     publish_extent=True)


prps2 = cell.stock(cytosol, "active_prps2_sites", U)
reaction = PrpsTwo(enzyme=prps2, atp=atp_c, amp=amp, sugar=r5p, product=prpp, pi=phosphate_c)
# Newly supplied PRPS2 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_prps2
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as prps2_location
from runs.nuclear_inventory import cell as prps2_inventory
from runs.contributions.l09_turnover import Access as prps2_access
prps2_unloaded = prps2_inventory.stock(prps2_location, "prps2_unloaded", U)
prps2_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    reaction,
    synthesis(prps2_unloaded, 0 * U / T, source="Separate PRPS2 pulse, no assumed isoform ratio."),
    degradation(prps2_unloaded, prps2_retirement, source="Borrow PRPS1 mean lifetime 20 T."),
)
start: dict[Stock, Quantity] = {prps2: 0 * U}
start[prps2_unloaded] = 0 * U
parts = (*parts,
    prps2_access(pool=prps2_unloaded).named("bl_prps2_unloaded_access"),
)
