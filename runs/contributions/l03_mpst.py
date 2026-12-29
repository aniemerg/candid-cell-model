"""P25325 RHEA:21740 by similarity. Select matrix MPST
(Reactome R-HSA-9035484), with TXN2 as the local dithiol
by hypothesis. Track sulfur on enzyme separately from the
three-carbon skeleton, which enters the matrix pyruvate pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_sqor import sulfide
from runs.contributions.l02_txnrd2 import reduced, oxidized
from runs.contributions.l03_pdk4 import substrate as pyruvate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfurRelay(Component):
    source = (
        "One persulfide per active site. Assume buffered protons, "
        "low substrate occupancy and nominal 1 T per step at unit "
        "reactants. Omit alternate sulfur acceptors and regulatory "
        "oxidation. TXNRD2 handles subsequent TXN2 reduction."
    )
    enzyme: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(
        rate=activity * enzyme * donor,
        per_cycle=[move(1, enzyme, intermediate), move(1, donor, keto)], publish_extent=True,
    )
    resolve = cycle(
        rate=activity * intermediate * dithiol,
        per_cycle=[move(1, intermediate, enzyme), move(1, dithiol, disulfide), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_mpst", U)
held = cell.stock(matrix, "mpst_persulfide", U)
donor = cell.stock(matrix, "mercaptopyruvate", U)
route = SulfurRelay(enzyme=active, intermediate=held, donor=donor, keto=pyruvate,
                    dithiol=reduced, disulfide=oxidized, product=sulfide)
# PMID 29449567 Data 2 row 2722, nondividing human hepatocytes.
# Apply mean of 316.509 and 356.78 h to free matrix fraction
# by analogy at 10 min/T, with transient intermediate protected.
loss = 0.693147 / (336.6445 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("mpst_access"),
    Access(pool=reduced).named("txn2_dithiol_access"),
    synthesis(active, loss * (1 * U), source="Balance unit active site supply."),
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# Compare PRDX3 recovery at equal TXN2 and variable MPST. Pyruvate
# formed here equals retained sulfur plus cumulative SQOR input.
start: dict[Stock, Quantity] = {active: 1 * U, held: 0 * U, donor: 0 * U}
