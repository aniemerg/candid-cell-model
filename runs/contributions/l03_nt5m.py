"""Q9NPB1 RHEA:11080. Human mitochondrial deoxyribonucleotidase.

PMID 16004879 apparent Km 0.30 mM dTMP and 0.16 mM dUMP.
Assume 1 mM per U accessible matrix monophosphate. Model competition
at a shared site with buffered water and metal. Cytosolic TYMS
products do not cross compartments. TK2 can spend ATP on the same
thymidine again, changing availability for deoxycytidine salvage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_tk2 import dt, dtmp
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixPyrimidineHydrolysis(Component):
    source = (
        "Approximate equal turnover at saturation, 1/T per active "
        "site for detectable recycling over the TK2 pulse. Preserve "
        "each nucleoside sum and release one phosphate per substrate."
    )
    enzyme: Stock = reads_amount(U)
    dtmp: Stock = reads_amount(U)
    dump: Stock = reads_amount(U)
    dt: Stock = reads_amount(U)
    du: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _t = dtmp / (0.30 * U)
    _u = dump / (0.16 * U)
    _common = turnover * enzyme / (1 + _t + _u)
    thymidylate = cycle(rate=_common * _t,
                        per_cycle=[spend(1, dtmp), form(1, dt), form(1, pi)], publish_extent=True)
    deoxyuridylate = cycle(rate=_common * _u,
                           per_cycle=[spend(1, dump), form(1, du), form(1, pi)], publish_extent=True)


active = cell.stock(matrix, "active_nt5m", U)
dump = cell.stock(matrix, "dump", U)
du = cell.stock(matrix, "deoxyuridine", U)
route = MatrixPyrimidineHydrolysis(enzyme=active, dtmp=dtmp, dump=dump, dt=dt, du=du, pi=phosphate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.01 * U / T, source="Balance a reference 0.1 U as for TK2."),
    degradation(active, 0.1 / T, source="Borrow TK2 turnover lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U, dump: 0 * U, du: 0 * U}
