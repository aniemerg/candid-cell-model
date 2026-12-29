"""At fixed C8 donor compare proghrelin acylation and free octanoate
entry through l10_octanal. Both branches release cytosolic CoA.
Matrix activation consumes separate matrix CoA. Use a dilute C8
pulse without substantial competing C16 occupancy of ACOT7.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_mboat4 import donor, coa
from runs.contributions.l03_acot7 import LongAcylHydrolysis, active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_octanal import acid


class OctanoylHydrolysis(LongAcylHydrolysis):
    source = (
        "Human-GEM 2.2 MAR20170 O00154 RHEA:30144. Borrow cytosolic "
        "ACOT7 1 U midpoint and 1/T activity as an upper comparison "
        "against its preferred C16 substrate. Water and H+ buffered."
    )


parts: tuple[Component, ...] = (
    OctanoylHydrolysis(enzyme=active, ester=donor, acid=acid, free=coa),
    Access(pool=donor).named("cytosolic_octanoyl_coa_access"),
)
start: dict[Stock, Quantity] = {}
