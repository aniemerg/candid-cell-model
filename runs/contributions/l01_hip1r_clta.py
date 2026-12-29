"""Recruit HIP1R upstream of cortactin-dependent capping.

PMID 14742709 links HIP1R to transient cortical endocytic contacts.
PMID 18165318 supports clathrin light-chain dependence of HIP1R
localization. Select homogeneous CLTA triskelia in interphase with
permissive membrane targeting. No mitotic TACC3 input. Assume a local
handoff before capping, without requiring simultaneous clathrin and
actin binding by one HIP1R.

Replace direct pit pulse with mobile HIP1R. Compare free cortactin
and barbed-end access at varying CLTA. Include one heavy trimer and
three light chains per deposited unit. Count HIP1R through the
existing pit, pair and cap states only after recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_clta import full
from runs.contributions.l12_hip1r import hip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PitDelivery(Component):
    source = (
        "Assume one recruitment opportunity per complete triskelion, "
        "1/(U T) encounter as in CLTA targeting and stable coat "
        "incorporation until after the observation window."
    )
    mobile: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(rate=capture * trimer * mobile,
                    per_cycle=[move(1, mobile, pit), move(1, trimer, deposited)],
                    publish_extent=True)


mobile = cell.stock(cytosol, "mobile_hip1r", U)
deposited = cell.stock(cytosol, "hip1r_recruiting_pit_cltc_clta", U)
parts: tuple[Component, ...] = (
    PitDelivery(mobile=mobile, trimer=full, pit=hip, deposited=deposited),
    Access(pool=full).named("clta_triskelion_access"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, deposited: 0 * U}
