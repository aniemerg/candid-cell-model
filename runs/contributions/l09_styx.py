"""Q8WUJ0. PMID 28007894 reports that STYX binds the FBXW7
F-box and excludes assembly into SCF. Restrict the interaction to
the free nuclear receptor before SKP1 engagement. No phosphatase
reaction and no active displacement of assembled ligase. Follow
MYC and cyclin E1 tagging with matched FBXW7 supply and varying
available STYX. Include masked in both free-partner balances.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_b56a import receptor
from runs.contributions.l09_beclin import BeclinRetention
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class FBoxMask(BeclinRetention):
    source = (
        "Assume one STYX per accessible FBXW7 F-box. Set binding "
        "and release to 1/(U T) and 0.5/T for comparison with SCF "
        "assembly. Hold the available STYX cohort fixed over this "
        "pulse. ERK-associated STYX is outside the supplied input."
    )


available = cell.stock(nucleus, "available_styx", U)
masked = cell.stock(nucleus, "styx_fbxw7", U)
parts: tuple[Component, ...] = (
    FBoxMask(anchor=available, complex_pool=receptor, tethered=masked),
    Access(pool=receptor).named("free_fbxw7_access"),
)
start: dict[Stock, Quantity] = {available: 0 * U, masked: 0 * U}
