"""Q99595, PMC4019027. Human translocase A contains TIMM17A
and DNAJC15. Keep this combination distinct from TIMM17B and
DNAJC19 up to delivery of completed PAM sites. Assume the same
capacity per site after assembly. Do not infer cargo preference.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_timm44 import pam16, free as timm44, PamPair
from runs.contributions.l03_timm23_core import CoreAssembly, Allocation, timm23, timm50, slots
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ACore(CoreAssembly):
    source = (
        "Count one inserted TIMM17A, TIMM23 and TIMM50 each. "
        "Borrow the B core assembly slope and assume no turnover "
        "of these mature chains over a short delivery pulse."
    )


class APartners(Allocation):
    source = (
        "Assume one MAGMAS:DNAJC15 and one TIMM44 per core. "
        "Borrow B pathway unit slopes. Reservation order is "
        "illustrative and HSPA9 remains exchangeable."
    )


timm17a, jc15, pair, motor, core = (
    cell.stock(matrix, name, U) for name in (
        "inserted_timm17a", "inserted_dnajc15", "magmas_dnajc15",
        "timm44_magmas_dnajc15", "tim23_a_core",
    )
)
parts: tuple[Component, ...] = (
    ACore(channel=timm23, partner=timm17a, receptor=timm50, core=core),
    PamPair(core=pam16, partner=jc15, bound=pair, off=0.5 / T).named("magmas_jc15"),
    Access(pool=pam16).named("magmas_partition"),
    Access(pool=pair).named("jc15_pair_partition"),
    APartners(core=pair, set_available=timm44, competent=motor).named("pam_a_motor"),
    APartners(core=core, set_available=motor, competent=slots).named("pam_a_complete"),
)
# Vary TIMM17A at limiting TIMM23 with and without DNAJC15.
# A core can hold TIMM50 away from SORT before motor arrival.
# Sum free, core and completed A slots for TIMM17A including
# completed slots currently delivering a precursor.
start: dict[Stock, Quantity] = {s: 0 * U for s in (timm17a, jc15, pair, motor, core)}
