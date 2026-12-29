"""MAR04722. Human CROT Q9UKG9 favors C6–C10. Reuse the
peroxisomal C6 stock consumed by hepatic NUDT7 and keep the
carnitine ester local pending evidence for an exit route.

At matched C6 input compare PAP release and ACAA1 turnover as
free carnitine changes. Count C6 in CoA ester, carnitine ester
and NUDT7 phosphopantetheine product. Reverse transfer recovers
hexanoyl-CoA while consuming the same free CoA pool as ACAA1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_nudt7 import donor
from runs.contributions.l07_crat import CarnitineBuffer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_crot import active, carnitine, coa, peroxisome
from runs.nuclear_inventory import cell


class HexanoylTransfer(CarnitineBuffer):
    source = (
        "Transfer the C8 1/(U² T) CROT scale to C6 under dilute "
        "combined occupancy. Borrow the CRAT unit equilibrium "
        "ratio as an assumption. No separate enzyme source."
    )


ester = cell.stock(peroxisome, "hexanoylcarnitine", U)
parts: tuple[Component, ...] = (
    HexanoylTransfer(enzyme=active, donor=donor, carnitine=carnitine, ester=ester, free=coa),
    Access(pool=donor).named("peroxisomal_hexanoyl_access"),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
