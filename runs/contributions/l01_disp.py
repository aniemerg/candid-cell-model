"""CPX-7725. DISP recruitment and displacement of actin-associated rods.

PMID 29467281 reports MYO6–LRCH3–DOCK7 association and LRCH3-dependent
septin displacement. Transfer the proposed mechanism to a conditional
neuronal pulse using l01_dock7 GEF. Count one of each per effective
assembly because molecular multiplicities are unresolved. Use one
SEPT2/6/7 rod per accessible ACTB contact without specifying a direct
bridge. Resolve displacement before DOCK7 returns to Rac exchange.

At matched LRCH3 vary DOCK7 and compare LIFT formation and BORG2
capture. Add docked and complete DISP to MYO6 carrier and LRCH3 totals.
Complete also holds one DOCK7. Each displaced footprint returns one
existing ACTB and a rod with two copies of each septin. No ATP charge
for passive tethering or inference of motor movement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_dock7 import gef
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_myosin import internal
from runs.contributions.l12_cdc42ep3 import rod
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DispContact(TransContact):
    source = "Assume LIFT docking 1/(U T) and 2 T residence for each reversible contact."


class SeptinRelease(Component):
    source = (
        "Model only the full DISP-dependent fraction of LRCH3 activity. "
        "Assume displacement in 1 T at unit DISP, with GEF freed on "
        "completion. No direct exchange on septin-bound nucleotides."
    )
    active: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    exchange: Stock = reads_amount(U)
    footprint: Stock = reads_amount(U)
    rod: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    displace = cycle(rate=encounter * active * footprint, publish_extent=True,
                     per_cycle=[move(1, active, docked), form(1, exchange),
                                move(1, footprint, rod), form(1, polymer)])


free, docked, active, footprint = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_lrch3", "myo6_lrch3", "myo6_lrch3_dock7", "sept267_actb_footprint",
))
parts: tuple[Component, ...] = (
    DispContact(receptor=free, sites=internal, occupied=docked).named("disp_lrch3"),
    DispContact(receptor=docked, sites=gef, occupied=active).named("disp_dock7"),
    DispContact(receptor=rod, sites=filament, occupied=footprint).named("disp_sept267"),
    SeptinRelease(active=active, docked=docked, exchange=gef,
                  footprint=footprint, rod=rod, polymer=filament),
    Access(pool=docked).named("disp_docked_access"),
    Access(pool=active).named("disp_active_access"),
    Access(pool=footprint).named("disp_septin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
