"""At fixed ABCB10 or HMOX2 delivery compare NADH expenditure
and residual NADPH for TXNRD1 across free phosphate inputs. The two
BLVRA routes compete for the same IX-alpha pigment. Count one pigment
per reduction and preserve each redox pair separately.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_blvra import active, bilirubin, biliverdin
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c


class PhosphateSensitiveBiliverdinReduction(Component):
    source = (
        "P53004 MAR04764. PMC1925240 supports neutral-pH activation "
        "of NADH-dependent BVR-A by phosphate. Assume 1 U Pi midpoint, "
        "10% basal activity and maximum dilute coefficient 0.1 times "
        "l01_blvra NADPH route given usual NADPH preference. Pi sensed "
        "without net consumption. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    pigment: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    _activation = (0.1 * U + phosphate) / (1 * U + phosphate)
    reduce = cycle(
        rate=activity * enzyme * pigment * donor * _activation,
        per_cycle=[move(1, pigment, product), move(1, donor, spent)], publish_extent=True,
    )


route = PhosphateSensitiveBiliverdinReduction(
    enzyme=active, pigment=biliverdin, product=bilirubin, donor=nadh, spent=nad, phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (route, Access(pool=biliverdin).named("cytosolic_biliverdin_access"))
start: dict[Stock, Quantity] = {}
