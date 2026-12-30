"""Human AK3 Q9UIJ7 RHEA:29863, PMID 32822537.

Use GTP as donor, ATP as an inhibitor. Apply measured apparent GTP Km
10 micromolar at an assumed 100 micromolar per U of available GTP.
The reported turnover of 57 per second cannot be mapped to T. Model
initial forward transfer while free GDP is low. AMP from aminoacylation
supplies ADP to ATP synthase, at a GTP cost competing with MTO1.
Each exchange conserves both adenylate and guanylate sums.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l03_rars2 import amp
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class GuanylateTransfer(Component):
    source = (
        "PMC8325564. Use a phenomenological ATP penalty with 3 U "
        "half inhibition at the reference ATP pool, leaving exact "
        "site occupancy unresolved. Assume 1 U AMP midpoint and "
        "1/T saturated turnover as in matrix AK4. Buffer magnesium."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ki = parameter(3 * U, within=(0.001, 1000))
    _available = enzyme * ki / (ki + inhibitor)
    recycle = cycle(
        rate=turnover * _available * donor / (0.10 * U + donor) * acceptor / (1 * U + acceptor),
        per_cycle=[move(1, donor, spent), move(1, acceptor, product)], publish_extent=True,
    )


active = cell.stock(matrix, "active_ak3", U)
route = GuanylateTransfer(enzyme=active, donor=gtp, spent=gdp, acceptor=amp,
                          product=adp_m, inhibitor=atp_m)
# AK3 (UniProt Q9UIJ7, RHEA:29863) supplies the matrix pool read by GuanylateTransfer.
# Combine matrix entry and maturation into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "AK3", active, 0.05 * U / T,
    source='Assume balanced import at unit active AK3.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow AK4 mean lifetime of 20 T without converting hours."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start.update(expression_birth.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l03_ak3_active_access"),
)
