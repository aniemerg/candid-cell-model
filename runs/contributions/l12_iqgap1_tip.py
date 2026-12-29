"""R-HSA-5672329, PMID 12110184. Select RAC1-GTP and a growing
EB1:CLIP170 tip. Assign the exchangeable junctional IQGAP1 cohort
access to these cortical contacts. No extra polymer demand as the
tip state is already localized by l12_mapre1.

At matched RAC1 activation vary IQGAP1 and follow dynactin recruitment
and available nephrin motifs. Both new forms retain one scaffold and
one GTP-loaded RAC1, the tether additionally one EB1 and CLIP1 dimer.
Assume release before GTP hydrolysis or dynactin access.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_iqgap1 import free
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dock4 import rac
from runs.contributions.l12_mapre1 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalTipCapture(BAF45Binding):
    source = (
        "Assume one effective contact at each step. Match EB1 "
        "and IQGAP1 unit encounters 1/(U T) and 1 T residence."
    )


primed = cell.stock(cytosol, "junction_iqgap1_rac1_gtp", U)
tether = cell.stock(cytosol, "iqgap1_rac1_gtp_eb1_clip170", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("junction_iqgap1_access"),
    Access(pool=primed).named("iqgap1_rac1_access"),
    CorticalTipCapture(scaffold=free, partner=rac, assembled=primed, release=1 / T).named("iqgap1_rac1"),
    CorticalTipCapture(scaffold=primed, partner=pair, assembled=tether, release=1 / T).named("iqgap1_tip"),
)
start: dict[Stock, Quantity] = {primed: 0 * U, tether: 0 * U}
