"""UBXN6/UBXD1. doi:10.1038/s41594-023-01126-0, intact human
p97 cryo-EM and ATPase assays. Select the inhibited ring ensemble
before UFD1-NPL4 engagement. Assume exclusion during remodeling
without displacing any assembled motor. Count one VCP hexamer in
each held state. Compare existing extraction and proteasome loading
at fixed attached client. Idle hydrolysis remains unresolved as for
unloaded VCP, so inhibition is represented by unavailable motors.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_plaa import PLAARecruitment
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import hexamer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RingRemodeling(PLAARecruitment):
    source = (
        "Select one multivalent UBXD1 per hexamer. Ignore partial "
        "occupancy of additional sites. Assume recruitment in 1 T at "
        "unit adaptor like UFD1 and release in 1 T like PLAA."
    )


ubxd1 = cell.stock(cytosol, "available_ubxd1", U)
held = cell.stock(cytosol, "remodeling_vcp_ubxd1", U)
parts: tuple[Component, ...] = (
    RingRemodeling(motor=hexamer, site=ubxd1, retained=held),
    Access(pool=ubxd1).named("ubxd1_access"),
    synthesis(ubxd1, 0 * U / T, source="Optional UBXD1 pulse."),
    degradation(ubxd1, 0.1 / T, source="Borrow VCP 10 T lifetime for free adaptor."),
)
start: dict[Stock, Quantity] = {ubxd1: 0 * U, held: 0 * U}
