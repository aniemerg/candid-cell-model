"""Conditional skeletal SR buffer for RyR1 and developmental RyR3.

At equal initial total calcium vary CASQ1 pair units, subtracting
single + twice double from the free SR preload. Compare initial RyR1
discharge, later RyR3 amplification and SERCA1 recapture. One CASQ1
equivalent contributes 30 pair units across all three states.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_casq2 import CardiacBuffer, Access, stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SkeletalBuffer(CardiacBuffer):
    source = (
        "R-HSA-2855020 P31415. PMC4389316 skeletal CSQ1 capacity "
        "50-80 Ca per chain, apparent Kd about 1-2 mM. Select 60, "
        "represented as 30 effective cooperative pairs. Borrow CASQ2 "
        "first and second capture 1 and 2/(U T), both off rates 2/T "
        "without mapping mM to U. Assume stable protein during one "
        "pulse. Resolve availability of lumenal calcium only, leaving "
        "direct junctin-dependent RyR1 inhibition unresolved."
    )


vacant, single, double = (cell.stock(cytosol, "sr_casq1_site_pair_" + label, U)
                          for label in ("empty", "one", "two"))
parts: tuple[Component, ...] = (
    Access(pool=single).named("casq1_single_access"),
    SkeletalBuffer(calcium=stored, vacant=vacant, single=single, double=double),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, single, double)}
