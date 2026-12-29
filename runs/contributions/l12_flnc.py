"""Q14315. PMC3207142 reports filamin 2 association with gamma
and delta sarcoglycan. PMID 17379241 supports dimeric filamin C.
Test an additional actin contact on the assembled muscle bridge.
Dystrophin at DAG1 and FLNC at sarcoglycan are assumed compatible.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.destinations import filament
from runs.contributions.l02_dgc_nidogen import complete
from runs.contributions.l12_dystrophin import ActinAnchor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SarcoglycanContact(ActinAnchor):
    source = (
        "One FLNC dimer per accessible quartet. Model simultaneous "
        "cortical actin capture and association using the same excess "
        "tracks and 1 T unit encounter as the dystrophin link. Assume "
        "a second contact delays bridge turnover until release, mean "
        "10 T. No direct change to dystrophin affinity inferred."
    )


dimer = cell.stock(cytosol, "mobile_muscle_flnc_dimer", U)
reinforced = cell.stock(cytosol, "flnc_dystrophin_dgc_laminin211_nidogen", U)
# The mobile dimer has several drawers and had no policy: the
# reinforcement here, the Xin contact of l01b_xirp1_flnc, the myopodin
# repeats of l12_synpo2 and the Z-line KY hold of l12b_ky_flnc all take
# a whole dimer, so the missing policy is added here with the
# declaration.
parts: tuple[Component, ...] = (
    SarcoglycanContact(surface=complete, linker=dimer, tracks=filament, anchored=reinforced),
    Access(pool=dimer).named("mobile_muscle_flnc_dimer_access"),
)
# At fixed complete bridges compare nidogen return. Count reinforced
# with complete in every bridge constituent and with free FLNC dimers.
start: dict[Stock, Quantity] = {dimer: 0 * U, reinforced: 0 * U}
