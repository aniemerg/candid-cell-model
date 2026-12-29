"""Q86WW8. PMID 35750769 Fig 3D supports an early PET191-stabilized
apo assembly and COA5 departure before COX17 joins. Resolve just the
IMS-facing COX19:COX11 site in this larger assembly, with other
partners permissive. No direct COA5:COX17 contact. Use matrix indexing
for the IMS as in l02_cox19.

At fixed COX19 and intermittent Cu-COX17 supply vary PET191 and
compare CuB delivery and SCO1 access. An unprotected site can fall
apart, exposing free subunits to turnover. Protected sites retain
one COX19, COX11 site and COA5 until unmasking. They contain no Cu.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_cox19 import escort, vacant, held
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApoStabilization(SkaPairing):
    source = "Borrow 1/(U T) COX19 capture and 2 T SURF1 residence before access by COX17."


class ApoEscape(Component):
    source = "Use the same 2 T escape as PET191 departure for unprotected apo sites."
    assembled: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    off = parameter(0.5 / T, nonnegative=True)
    separate = cycle(rate=off * assembled, per_cycle=[move(1, assembled, site), form(1, partner)],
                     publish_extent=True)


free = cell.stock(matrix, "ims_available_coa5", U)
protected = cell.stock(matrix, "ims_coa5_cox19_apo_cox11", U)
parts: tuple[Component, ...] = (
    ApoStabilization(first=held, second=free, pair=protected),
    ApoEscape(assembled=held, site=vacant, partner=escort),
    Access(pool=held).named("apo_cox19_cox11_access"),
    Access(pool=free).named("ims_coa5_access"),
    synthesis(free, 0 * U/T, source="Optional mature IMS PET191 supply."),
    degradation(free, 0.05/T, source="Borrow unbound COX19 20 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, protected: 0 * U}
