"""R-HSA-9860168, PMID 30729664, human atrial fibroblasts and
UTR reporter evidence for miR-23b-3p. Assume reversible initiation
exclusion on an optional fibroblast message cohort. Treat first
occupancy as sufficient for repression and omit simultaneous let-7
binding. Compare miR-23b at equal let-7 input for shared SEC61
demand and Golgi arrival. Each occupied site removes one
guide-loaded AGO2 and one TNRC6C until release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_mir132 as risc, l06_tgfbr3 as receptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


guide, loaded, bound = (
    cell.stock(cytosol, key, U) for key in
    ("mir23b_3p", "ago2_mir23b_3p", "tgfbr3_mir23b")
)
parts: tuple[Component, ...] = (
    Access(pool=receptor.message).named("tgfbr3_message_access"),
    Access(pool=loaded).named("mir23b_access"),
    # Borrow miR-132 1 T unit capture, 1 T residence and 0.25/T guide loss.
    risc.Mecp2Target(guide=guide, ago2=risc.ago.ago2, loaded=loaded, effector=risc.effector,
                     message=receptor.message, bound=bound).named("tgfbr3_mir23b_capture"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (guide, loaded, bound)}


# R-HSA-9860139. PMID 30729664 distinguishes two sites. Permit either
# order with independent kinetics matching the first site. Count the
# double state once as RNA, twice as scaffold and once for each guide.
guide27, loaded27, bound27, both = (
    cell.stock(cytosol, key, U) for key in
    ("mir27b_3p", "ago2_mir27b_3p", "tgfbr3_mir27b", "tgfbr3_mir23b_mir27b")
)
parts += (
    Access(pool=loaded27).named("mir27b_access"),
    Access(pool=bound27).named("tgfbr3_27b_access"),
    Access(pool=bound).named("tgfbr3_23b_access"),
    Access(pool=both).named("tgfbr3_double_access"),
    risc.Mecp2Target(guide=guide27, ago2=risc.ago.ago2, loaded=loaded27, effector=risc.effector,
                     message=receptor.message, bound=bound27).named("tgfbr3_mir27b_capture"),
    receptor.FamilyCapture(loaded=loaded27, effector=risc.effector, template=bound,
                           bound=both).named("tgfbr3_27_after_23"),
    receptor.FamilyCapture(loaded=loaded, effector=risc.effector, template=bound27,
                           bound=both).named("tgfbr3_23_after_27"),
)
start.update({s: 0 * U for s in (guide27, loaded27, bound27, both)})
