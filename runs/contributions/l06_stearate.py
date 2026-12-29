"""Human-GEM 2.2 MAR00249 and MAR02957 RHEA:33616.
One accessible C18:0 pool feeds ACSL1 on the cytosolic face.
l05_stearate owns that P33121 reaction and the ACOT1 return.
Count a single ATP to AMP and PPi debit per activation. Compare
SCD1 oleoyl output and CPT1 delivery with bath stearate input.
Include the ACOT1-bound chain. Exclude matrix ACOT2 product.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_palmitoleate_return import FreeMonoenePassage
from runs.contributions.l05_stearate import acid
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StearatePassage(FreeMonoenePassage):
    source = (
        "Select the mobile unbound fraction only. Borrow effective "
        "palmitoleate exchange at 0.5/T with equal effective volumes. "
        "Hepatocyte ACSL1 half-lives 82.6 and 93.9 h (PMID 29449567 "
        "row 73) do not calibrate T. Retain existing supply and loss."
    )


bath = cell.stock(cytosol, "extracellular_stearate", U)
parts: tuple[Component, ...] = (
    StearatePassage(bath=bath, free=acid),
    Access(pool=acid).named("cytosolic_stearate_access"),
)
start: dict[Stock, Quantity] = {bath: 0 * U}
