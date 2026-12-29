"""Q9UJS0 RHEA:70783. PMID 11566871 measured 80.3 micromol/min/g
toward aspartate for citrin versus 24.7 for aralar. For citrin use
the later purified protein interpretation (S2212877824001789):
retained calcium binding need not imply direct calcium gating. Count
transport-competent protomers within inner membrane homodimers.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_aspg import asp
from runs.contributions.l03_ears2 import glutamate as glu_m
from runs.contributions.l03_got2 import aspartate
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CitrinExchange(Component):
    source = (
        "Select the net aspartate export interval, assuming rapid IMS "
        "access. Borrow the Vmax ratio to scale the aralar basal 0.1 "
        "U/T unit-input flux, assuming similar active mass and affinities. "
        "One inward proton per imported glutamate, no second charge cost."
    )
    carrier: Stock = reads_amount(U)
    inner_asp: Stock = reads_amount(U)
    outer_asp: Stock = reads_amount(U)
    inner_glu: Stock = reads_amount(U)
    outer_glu: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    activity = parameter((0.1 * 80.3 / 24.7) / (U * U * U * T), nonnegative=True)
    transport = cycle(
        rate=activity * carrier * inner_asp * outer_glu * drive,
        per_cycle=[spend(1, inner_asp), spend(1, outer_glu), spend(1, drive),
                   form(1, outer_asp), form(1, inner_glu)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a13", U)
route = CitrinExchange(carrier=active, inner_asp=aspartate, outer_asp=asp,
                       inner_glu=glu_m, outer_glu=glutamate, drive=gradient)
# PMID 29449567 Data 2 row 4398. Human nondividing hepatocyte
# gene-level half-lives 573.61 and 553.115 h. Assume competent
# carrier follows their mean and use GC1 local 10 min/T conversion.
loss_rate = 0.693147 / (563.3625 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss_rate * (1 * U), source="Balance unit hepatic citrin availability."),
    degradation(active, loss_rate, source="Hepatocyte half-life proxy documented above."),
)
# At fixed matrix Asp vary citrin relative to aralar. Both compete
# with DARS2 and conserve Asp and Glu separately across the membrane.
start: dict[Stock, Quantity] = {active: 1 * U}
