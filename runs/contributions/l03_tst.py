"""Human-GEM MAR20203, Q16762 RHEA:55979. PMC4223297
human rhodanese at pH 7.4 favors thiosulfate formation.
Compete with ETHE1 for GSSH and UCP5/6 for matrix sulfite.
Exclude cytosolic TSTD1 and retain thiosulfate in the matrix.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_ethe1 import gssh, reduced, sulfite
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThiosulfateTransfer(Component):
    source = (
        "Table 3 reverse apparent Km approximately 20 mM GSH "
        "and 0.3 mM thiosulfate. Borrow ETHE1 local 1 mM/U. "
        "Use unit forward scales and 1/T versus 0.1/T reverse "
        "as illustrative bias. Pool persulfidated enzyme and "
        "approximate competition with a common binding denominator."
    )
    enzyme: Stock = reads_amount(U)
    persulfide: Stock = reads_amount(U)
    sulfite: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    forward = parameter(1 / T, nonnegative=True)
    reverse = parameter(0.1 / T, nonnegative=True)
    _a = persulfide / (1 * U)
    _b = sulfite / (1 * U)
    _c = thiol / (20 * U)
    _d = product / (0.3 * U)
    _free = enzyme / (1 + _a + _b + _a * _b + _c + _d + _c * _d)
    store = cycle(rate=forward * _free * _a * _b,
                  per_cycle=[move(1, persulfide, thiol), move(1, sulfite, product)],
                  publish_extent=True)
    release = cycle(rate=reverse * _free * _c * _d,
                    per_cycle=[move(1, thiol, persulfide), move(1, product, sulfite)],
                    publish_extent=True)


active = cell.stock(matrix, "active_tst", U)
thio = cell.stock(matrix, "thiosulfate", U)
# PMID 29449567 Data 2 row 6304. Mean of two primary hepatocyte
# half-lives as matrix proxy, assuming 10 min per T.
loss = 0.693147 / (239.4775 * 6 * T)
parts: tuple[Component, ...] = (
    ThiosulfateTransfer(enzyme=active, persulfide=gssh, sulfite=sulfite, thiol=reduced, product=thio),
    Access(pool=gssh).named("matrix_gssh_access"),
    synthesis(active, loss * (1 * U), source="Assume unit mature TST delivery balance."),
    degradation(active, loss, source="Hepatocyte TST half-life proxy above."),
)
# GSSH + sulfite + twice thiosulfate counts transferable sulfur.
# Each net storage event returns one GSH to SQOR and GLRX2.
start: dict[Stock, Quantity] = {active: 1 * U, thio: 0 * U}


# TST (UniProt Q16762, RHEA:16881) supplies the matrix pool read by ThiosulfateTransfer.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TST", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
