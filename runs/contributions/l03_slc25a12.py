"""O75746 RHEA:70783. PMID 11566871 reports electrogenic exchange
in reconstituted carriers and stimulation by extramitochondrial calcium.
The aspartate transport Vmax of 24.7 micromol/min/g protein is assay
specific. Neither reconstitution yield nor active protein mass per U
is known. Select the polarized forward limb for a malate-aspartate
shuttle pulse. Do not infer complete shuttle flux or NADH transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_aspg import asp
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_ears2 import glutamate as glu_m
from runs.contributions.l03_got2 import aspartate
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AralarExchange(Component):
    source = (
        "Assume rapid equilibration of IMS substrates with cytosol. "
        "Consume one inward proton drive equivalent per Asp exported "
        "and Glu imported. Ca regulates from outside without net uptake. "
        "Use the MCU 1 U Ca scale, half basal activity and 0.1 U/T at "
        "unit substrates, carrier and drive before Ca enhancement."
    )
    carrier: Stock = reads_amount(U)
    matrix_asp: Stock = reads_amount(U)
    cyt_asp: Stock = reads_amount(U)
    matrix_glu: Stock = reads_amount(U)
    cyt_glu: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    exchange = cycle(
        rate=activity * carrier * matrix_asp * cyt_glu * drive * (1 + ca / (half + ca)),
        per_cycle=[spend(1, matrix_asp), spend(1, cyt_glu), spend(1, drive),
                   form(1, cyt_asp), form(1, matrix_glu)],
        publish_extent=True,
    )


active = cell.stock(matrix, "inner_membrane_slc25a12", U)
route = AralarExchange(carrier=active, matrix_asp=aspartate, cyt_asp=asp, matrix_glu=glu_m,
                       cyt_glu=glutamate, drive=gradient, ca=calcium)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume unit active aralar replacement."),
    degradation(active, 0.05 / T, source="Borrow GOT2 20 T mean lifetime."),
)
# At fixed GOT2 input compare DARS2 and DARS1 access with carrier
# activity on and off. Transport preserves each amino acid across faces.
start: dict[Stock, Quantity] = {active: 1 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l03_slc25a12_active_access"),
)


from runs.protein_lifetimes import lifetime as measured_lifetime

life_slc25a12 = measured_lifetime("SLC25A12", active)
parts = life_slc25a12.renew(parts)
start.update(life_slc25a12.start)
