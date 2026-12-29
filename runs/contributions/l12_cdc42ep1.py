"""Q00587. PMID 39503295 describes epithelial BORG5 regulation
of septin organization and a SEPT6/7 interface. Restrict the shared
hexamer pulse to cortical contacts. Test whether BORG5 occupancy
limits BORG2-dependent nucleation. No direct cadherin binding inferred
from high-throughput association, no prediction of tissue mechanics.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cdc42ep2 import EffectorBuffer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_fgd5 import gtp
from runs.contributions.l12_cdc42ep3 import rod
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BorgFiveBinding(EffectorBuffer):
    source = (
        "Q00587, PMIDs 10490598 and 11584266. Assume active CDC42 "
        "and assembled septins recruit mutually exclusive BORG5 pools. "
        "Use one effective BORG contact per hexamer as for BORG2 and "
        "1/(U T) binding, 2 T residence on either partner. Return "
        "CDC42 still GTP-bound. Ignore turnover during this pulse."
    )


mobile = cell.stock(cytosol, "available_cdc42ep1", U)
held = cell.stock(cytosol, "cdc42_gtp_cdc42ep1", U)
organized = cell.stock(cytosol, "cortical_sept267_cdc42ep1", U)
parts: tuple[Component, ...] = (
    Access(pool=rod).named("sept267_rod_access"),
    Access(pool=mobile).named("cdc42ep1_access"),
    BorgFiveBinding(switch=gtp, effector=mobile, bound=held).named("borg5_cdc42"),
    BorgFiveBinding(switch=rod, effector=mobile, bound=organized).named("borg5_sept267"),
)
# Vary BORG5 at equal BORG2 and follow ACTB monomer use. Count two of
# each septin per organized unit and one CDC42-GTP in held.
start: dict[Stock, Quantity] = {mobile: 0 * U, held: 0 * U, organized: 0 * U}
