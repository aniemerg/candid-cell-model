"""Q15291. PMC2782018 Table 2 measured RbBP5-Ash2L Kd 0.75 µM
and koff 4.4e-4/s by human MLL1 core sedimentation analysis. Use
their one ASH2L plus two DPY30 subassembly and assume DPY30 does
not perturb the binary affinity. Resolve the existing free RAD
pool only. Leave WDR5 capture and exchange to the KMT2 modules.

Compare one available ASH2L:DPY30₂ equivalent with zero or one
extra RBBP5 at fixed WDR5 and unassembled KMT2A. Follow KMT2A
recovery, exchange to KMT2C/D and H3K4me1. Each RAD and each WRAD
core retains one RBBP5, one ASH2L and two DPY30. Existing intact
core turnover carries these subunits. Conserve free inputs over
the short assembly pulse without another synthesis route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_wdr5 import rad
from runs.nuclear_inventory import cell, nucleus


class RadAssembly(Component):
    source = (
        "Preserve the binary affinity relative to a 1 µM reference "
        "represented locally by 1 U. Use 0.75 U apparent midpoint. "
        "Borrow 0.05/T dissociation from WdrExchange because T has "
        "no mapping to seconds. Association equals off rate divided by Kd."
    )
    subunit: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    off = parameter(0.05 / T, nonnegative=True)
    midpoint = parameter(0.75 * U, within=(0.001, 1000))
    bind = cycle(rate=off * subunit * complement / midpoint,
                 per_cycle=[move(1, complement, assembled), spend(1, subunit)], publish_extent=True)
    release = cycle(rate=off * assembled,
                    per_cycle=[move(1, assembled, complement), form(1, subunit)])


rbbp5 = cell.stock(nucleus, "free_rbbp5", U)
complement = cell.stock(nucleus, "ash2l_dpy30_dimer", U)
parts: tuple[Component, ...] = (
    RadAssembly(subunit=rbbp5, complement=complement, assembled=rad),
    RemodelerAccess(pool=rad).named("free_rad_access"),
)
start: dict[Stock, Quantity] = {rbbp5: 0 * U, complement: 0 * U}
