"""R-HSA-1912362. Human thymocyte development PMID 21551231
supports miR-150 targeting NOTCH3. Select a mature guide and message
pulse without requiring the epithelial promoter input. Count loaded
and target-bound AGO2 once each. Only bound guide holds TNRC6C.
At matched templates compare NOTCH3 starts and the availability
of the shared effector for MeCP2. Committed ribosomes can finish.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_mir132 as risc, l05_notch3 as notch
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NotchThreeCapture(risc.Mecp2Target):
    source = (
        "R-HSA-1912362. Borrow miR-132 unit-input binding and "
        "1/T release. Assume reversible initiation blockade with "
        "one guide per template and no slicing."
    )


guide, loaded, bound = (
    cell.stock(cytosol, name, U)
    for name in ("mir150", "ago2_mir150", "notch3_mir150_ago2_tnrc6c")
)
parts: tuple[Component, ...] = (
    Access(pool=loaded).named("mir150_loaded_access"),
    Access(pool=notch.message).named("notch3_template_access"),
    NotchThreeCapture(guide=guide, ago2=risc.ago.ago2, loaded=loaded,
                      effector=risc.effector, message=notch.message, bound=bound),
)
start: dict[Stock, Quantity] = {guide: 0 * U, loaded: 0 * U, bound: 0 * U}
