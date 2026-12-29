"""Q9BYE9 and PMIDs 24725409, 26812018. Resolve the accessory
set of l12_calml4's CDHR2 cargo as intestinal USH1C and ANKS4B.
Replace a basal pulse with ER CDHR2 and free accessory proteins.
At equal CDHR5 compare COPII capacity, MYO7B use and adhesion
with variable USH1C. Each basal, moving, tip and linked CDHR2
retains one accessory set. Only loaded holds coat. Do not assign
the same accessory pulse to preloaded CDHR5.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_calml4 import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class BrushAdaptor(BAF45Binding):
    source = "Assume 1:1 ANKS4B and USH1C preassociation at 1/(U T) and 2 T residence."


class CargoCommitment(Component):
    source = (
        "Assume standard COPII transit to the microvillar base, "
        "then stable attachment to the CDHR2 tail before motor "
        "capture. Borrow MYO7B 1 T unit-input encounter. Stable "
        "components for this pulse without liver lifetime scaling."
    )
    exposed: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=on * pair * exposed,
                 per_cycle=[move(1, exposed, ready), spend(1, pair)], publish_extent=True)


er, loaded, transit, golgi, exposed, harmonin, anks4b, pair = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_cdhr2", "copii_cdhr2", "outbound_cdhr2", "golgi_cdhr2",
        "basal_unpaired_cdhr2", "intestinal_ush1c", "free_anks4b", "ush1c_anks4b",
    )
)
# Measured: non-dividing primary human hepatocyte half-lives (Mathieson
# et al., PMID 29449567, Data 2 row 6829): CDHR2 16.154 h (r2 0.965) and
# 15.397 h (r2 0.977). Mean on this cell's 10 min per T clock, the
# mapping l03_gfm2 and l01b_pde4dip_akap9 use, replacing this file's
# earlier "without liver lifetime scaling". Hepatocytes carry an apical
# canalicular surface rather than an intestinal brush border, so the
# tissue is borrowed for this cohort. The whole-protein rate is applied
# once, to the unpaired surface pool, which is the accessible form:
# molecules held in COPII, cargo, tip and bridge states are retired only
# after they return to it. That understates total loss and is replaceable.
cdhr2_loss = 0.693147 / (15.7755 * 6 * T)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named("cdhr2_export"),
    SurfaceDelivery(arrived=golgi, exposed=exposed).named("cdhr2_surface"),
    BrushAdaptor(scaffold=harmonin, partner=anks4b, assembled=pair),
    Access(pool=pair).named("cdhr2_adaptor_access"),
    CargoCommitment(exposed=exposed, pair=pair, ready=cargo),
    # Commitment and retirement now both draw on the unpaired surface
    # pool, so the owner publishes the split once here.
    Access(pool=exposed).named("basal_unpaired_cdhr2_access"),
    degradation(exposed, cdhr2_loss, source="PMID 29449567 Data 2 row 6829; see the note above."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
