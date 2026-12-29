"""MAR04755 P50336 RHEA:25576. Choose the matrix-facing
PPOX model of doi:10.1371/journal.pone.0135896 over older
IMS-facing topology. PMID 25157825 supports TMEM14C-dependent
protoporphyrinogen IX import in murine erythroid systems.
Assume the same net transport in human mitochondria, without
requiring TMEM14C alone to suffice. CPOX still supplies the
IMS side. FECH now sees product directly. Oxygen is shared.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_txnrd2 import peroxide
from runs.contributions.l03_fech import ring
from runs.contributions.l03_tmlhe import oxygen
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RingOxidation(Component):
    source = (
        "Keep FAD on PPOX. Pool sequential oxygen reductions "
        "at one effective 1 U oxygen midpoint. Borrow FECH "
        "maximal 1/T turnover and 1 U ring midpoint. Assign "
        "one T transit at unit import machinery while PPOX "
        "draws down matrix substrate."
    )
    enzyme: Stock = reads_amount(U)
    importer: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    transfer = flow(source=precursor, target=inside,
                    rate=transit * importer * precursor, publish_total=True)
    oxidize = cycle(
        rate=turnover * enzyme * inside / (1 * U + inside) * oxygen / (1 * U + oxygen),
        per_cycle=[spend(1, inside), spend(3, oxygen), form(1, available), form(3, peroxide)],
        publish_extent=True,
    )


active, precursor, inside, carrier = (
    cell.stock(matrix, name, U) for name in (
        "matrix_active_ppox", "ims_protoporphyrinogen_ix", "protoporphyrinogen_ix",
        "active_tmem14c_import",
    )
)
route = RingOxidation(enzyme=active, precursor=precursor, oxygen=oxygen,
                      peroxide=peroxide, importer=carrier, inside=inside, available=ring)
# Niu PMID 35579278 row 4519, primary hepatocyte median 111000
# copies/cell cannot set active erythroid sites. Normalize both.
parts: tuple[Component, ...] = (
    route,
    *(part for protein in (active, carrier) for part in (
        synthesis(protein, 0.05 * U / T, source="Assume unit active delivery balance."),
        degradation(protein, 0.05 / T, source="Borrow FECH mean lifetime of 20 T."),
    )),
)
# At fixed iron vary import. Each new ring supplied to FECH costs
# three oxygen and adds three peroxide to PRDX3 and GPX1 demand.
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, inside: 0 * U, carrier: 1 * U}
