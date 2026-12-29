"""Q9BQT8 RHEA:71739 PMID 11083877. Follow reversible exchange
of C6 oxoadipate and C5 oxoglutarate. Choose the two dianions
and assume no electrical debit, rapid outer membrane equilibration
and matched effective volumes. Omit other transported species.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dhtkd1 import substrate
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OxoacidCarrier(Component):
    source = (
        "Borrow SLC25A11 symmetric shared turnover at 1/T with "
        "illustrative 1 U apparent midpoint for either dianion. "
        "Forward flux can be sustained by matrix oxoadipate use."
    )
    carrier: Stock = reads_amount(U)
    c6_out: Stock = reads_amount(U)
    c6_in: Stock = reads_amount(U)
    c5_out: Stock = reads_amount(U)
    c5_in: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * carrier / (1 * U + c6_in + c5_in) / (1 * U + c6_out + c5_out)
    enter = cycle(
        rate=_scale * c6_out * c5_in,
        per_cycle=[move(1, c6_out, c6_in), move(1, c5_in, c5_out)], publish_extent=True,
    )
    leave = cycle(
        rate=_scale * c6_in * c5_out,
        per_cycle=[move(1, c6_in, c6_out), move(1, c5_out, c5_in)], publish_extent=True,
    )


active = cell.stock(matrix, "inserted_slc25a21", U)
outside = cell.stock(cytosol, "oxoadipate", U)
route = OxoacidCarrier(carrier=active, c6_out=outside, c6_in=substrate,
                       c5_out=keto, c5_in=alpha_ketoglutarate)
parts: tuple[Component, ...] = (
    route, Access(pool=substrate).named("matrix_oxoadipate_access"),
    synthesis(active, 0 * U / T, source="Conditional inserted cohort."),
    degradation(active, 0.05 / T, source="Borrow SLC25A42 mean lifetime 20 T."),
)
# At fixed C6 pulse vary matrix C5. Each net import supplies one
# DHTKD1 substrate and restores one cytosolic BBOX1 cosubstrate.
start: dict[Stock, Quantity] = {active: 0 * U, outside: 0 * U}
