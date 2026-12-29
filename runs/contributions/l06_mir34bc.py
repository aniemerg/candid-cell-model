"""R-HSA-5687113, PMIDs 21329875, 21329882 and 22800433.

Resolve separate miR-34b and miR-34c inputs. Exclude both from the
l04_mir34 family pulse and generic AGO2 guides. Treat one effective
repressed state per MYC message, competing with ELAVL1 capture.
Interpret this exclusion as coarse graining, without assigning a
shared footprint. Both guides reuse the same AGO2 and TNRC6C pools
as miR-132. Only free templates enter this branch. Ribosomes already
engaged continue into the existing MYC transcription factor pool.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_mir132 as risc, l06_elavl1 as myc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MycTarget(risc.Mecp2Target):
    source = (
        "Borrow miR-132 guide turnover of 0.25/T and unit-input 1/T "
        "target capture and release. Assume equal rates because relative "
        "potency on the selected human MYC transcript is unresolved."
    )


guides = tuple(cell.stock(cytosol, "mir34" + suffix, U) for suffix in "bc")
loaded = tuple(cell.stock(cytosol, "ago2_mir34" + suffix, U) for suffix in "bc")
held = tuple(cell.stock(cytosol, "myc_ago2_tnrc6c_mir34" + suffix, U) for suffix in "bc")
parts: tuple[Component, ...] = (
    Access(pool=myc.message).named("myc_template_access"),
    Access(pool=risc.effector).named("tnrc6c_access"),
    *(part for suffix, guide, pool, bound in zip("bc", guides, loaded, held) for part in (
        MycTarget(guide=guide, ago2=risc.ago.ago2, loaded=pool, effector=risc.effector,
                  message=myc.message, bound=bound).named("myc_mir34" + suffix),
        Access(pool=pool).named("mir34" + suffix + "_access"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*guides, *loaded, *held)}
