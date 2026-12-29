"""PMC2262956, Rab8 and Rab13 coordination by JRAB/MICAL-L2.

Compare surface CDH1 return and PKD2 delivery with varying Rab13-GTP
in a polarized epithelial pulse. One JRAB per contact, one loaded
GTPase retained until release. Only the Rab8 carrier also holds a
complete AJAP1:CDH1:CTNNB1 unit. No occludin cargo assigned to Rab8.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ajap1 import internal, contact
from runs.contributions.l01_ndrg1 import CadherinReturn
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_rabin8 import active as rab8
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab13 import active as rab13
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JrabContact(SkaPairing):
    source = (
        "PMC2262956 epithelial Rab8A and Rab13 recruitment. Assume one "
        "alternative contact, equal 1/(U T) association and 0.5/T "
        "escape. Hepatocyte copies do not calibrate junctional abundance."
    )


class JrabReturn(CadherinReturn):
    source = (
        "Transfer epithelial E-cadherin recycling to the shared AJAP1 "
        "cohort with intact contacts. Borrow NDRG1 1/(U T) loading "
        "and 1/T return. Leave Rab8A reset to the existing GAP routes."
    )


free, ready, reserved, loaded = states = tuple(cell.stock(cytosol, name, U) for name in
    ("available_micall2", "rab8a_gtp_jrab", "rab13_gtp_jrab", "rab8a_jrab_ajap1_cdh1_ctnnb1"))
parts: tuple[Component, ...] = (
    JrabContact(first=free, second=rab8, pair=ready).named("jrab_rab8a"),
    JrabContact(first=free, second=rab13, pair=reserved).named("jrab_rab13"),
    Access(pool=free).named("jrab_access"),
    Access(pool=ready).named("jrab_rab8_access"),
    Access(pool=reserved).named("jrab_rab13_access"),
    Access(pool=internal).named("ajap1_cdh1_return_access"),
    JrabReturn(ready=ready, cargo=internal, loaded=loaded, surface=contact, switch=rab8, effector=free),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
