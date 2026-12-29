"""OPM-P01308-Q86TI0. Insulin acts through INSR, IRS1, PI3K
and l11_ins_akt2. Compare Rab10 and GLUT4 delivery over an insulin
pulse at fixed AMPK. Only the vesicle-accessible cohort acts on
local Rab10. Count sites across local, pT596 and all l11_tbc1d1
S237 forms. Limit this comparison to alternative first marks.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_c2cd5 import akt2
from runs.contributions.l11_tbc1d1 import local, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InsulinSensitiveRelease(Component):
    source = (
        "PMC3922499 human muscle T596. PMC6240868 full-length "
        "TBC1D1 supports AKT-dependent reduced IRAP association "
        "with preserved intrinsic GAP activity. Assume AKT2 as "
        "for AS160, T596 sufficient for rapid dissociation. Borrow "
        "S237 transfer 1/(U² T) and 2 T effective reset including "
        "buffered phosphatase and vesicle return. No dimer required."
    )
    kinase: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * available * atp,
                 per_cycle=[move(1, available, released), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=recovery * released,
                    per_cycle=[move(1, released, available), form(1, pi)], publish_extent=True)


released = cell.stock(cytosol, "tbc1d1_pt596", U)
parts: tuple[Component, ...] = (
    InsulinSensitiveRelease(kinase=akt2, available=local, released=released,
                            atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {released: 0 * U}
