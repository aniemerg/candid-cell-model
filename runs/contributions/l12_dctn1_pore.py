"""Q14203. PMC2930408, PLK1-dependent p150 Ser179 phosphorylation
and nuclear-envelope localization in prophase. Represent enrichment
as longer residence on existing RanBP2-docked BICD2 motors. This
kinetic interpretation and the choice of motor subset are assumptions.
No separate free DCTN1 is charged. Nondividing hepatocyte turnover
(PMID 29449567) cannot calibrate a mitotic occupancy interval.

At matched CDK1 and pore motif pulses vary mobile PLK1. Compare Rab6
transport and retained motors. A marked complex retains one primed
RanBP2, one BICD2 dimer, dynein and dynactin including both p150s.
Count one additional phosphate until the motor returns to retained.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_bicd2 import retained, atp_c, adp_c
from runs.contributions.l01_fscn1 import FascinMark
from runs.contributions.l01_gravin import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProphaseRetention(FascinMark):
    source = (
        "One accessible p150 Ser179 per pore motor, at the same "
        "1/(U² T) scale as RanBP2 priming. Require phosphate removal "
        "before escape through the existing BICD2 route."
    )


class PoreReset(Component):
    source = (
        "Assume buffered phosphatase and water with 2 T dwell "
        "matching unmarked pore motor residence. Keep RanBP2 primed."
    )
    marked: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reset = parameter(0.5 / T, nonnegative=True)
    remove = cycle(rate=reset * marked, per_cycle=[move(1, marked, docked), form(1, pi)])


marked = cell.stock(cytosol, "p_ranbp2_bicd2_motor_dctn1_ps179", U)
parts: tuple[Component, ...] = (
    ProphaseRetention(kinase=free, free=retained, marked=marked, atp=atp_c, adp=adp_c),
    Access(pool=retained).named("ranbp2_motor_access"),
    PoreReset(marked=marked, docked=retained, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
