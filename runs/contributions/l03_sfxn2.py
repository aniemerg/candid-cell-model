"""Q96NB2 RHEA:35031. PMC6300058 reports SFXN2 complementation
of glycine demand and PMC8101445 implicates TIM22 in sideroflexin
import. Follow only the inner membrane cohort. Resolve competition
with ANT1 for carrier delivery before SFXN2 can supply SHMT2.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_sfxn3 import SerineImport, cytosolic, serine
from runs.contributions.l03_timm9 import TIMCarrierDelivery, slots, timm22
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SFXN2Transport(SerineImport):
    source = (
        "Q96NB2. Borrow SFXN3 model coefficient 1/T and SFXN1 "
        "0.17 U serine midpoint at 1 mM/U. Assume inward pulse, "
        "no specified counterion and no outer membrane limitation."
    )


precursor, held, engaged, active = (
    cell.stock(matrix, name, U) for name in (
        "ims_sfxn2_precursor", "tim_bound_sfxn2", "timm22_sfxn2", "inserted_sfxn2",
    )
)
delivery = TIMCarrierDelivery(free=slots, client=precursor, held=held, gate=timm22,
                              engaged=engaged, inserted=active).named("sfxn2_import")
route = SFXN2Transport(carrier=active, outside=cytosolic, inside=serine)
parts: tuple[Component, ...] = (
    delivery, route,
    synthesis(precursor, 0 * U / T, source="Optional precursor pulse at TOM exit."),
    degradation(active, 0.05 / T, source="Borrow ANT1 inserted lifetime of 20 T."),
)
# With fixed cytosolic serine vary competing TIM22 cargo and compare
# SHMT2 glycine output. Include bound and engaged in site balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, held, engaged, active)}
