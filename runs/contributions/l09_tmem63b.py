"""TMEM63B contribution to a finite extracellular calcium pulse.

Q5T3F8 RHEA:29671. PMID 37543036 supports monomeric high-threshold
mechanogating. PMID 38127458 motivates an inward calcium component
during membrane stretch in alveolar cells. Keep other permeant ions
buffered. No fixed counterion, lipid cotransport or voltage response.
Compare mitochondrial uptake at matched bath load and SERCA supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l11_pkd1l3 import bath
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class StretchEntry(Component):
    source = (
        "Drive is the assumed fraction of channels above threshold, "
        "without a mapping to force. Use 1 T gating at full drive "
        "and 2 T open residence. Represent low conductance by one "
        "tenth the TRPM1 unit permeability as an illustrative choice."
    )
    resting: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive = parameter(0, within=(0, 1))
    opening = parameter(1 / T, nonnegative=True)
    closing = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    recruit = flow(source=resting, target=opened, rate=drive * opening * resting)
    reset = flow(source=opened, target=resting, rate=closing * opened)
    conduct = flow(source=outside, target=inside, rate=permeability * opened * outside,
                   publish_total=True)


resting = cell.stock(cytosol, "surface_tmem63b_resting", U)
opened = cell.stock(cytosol, "surface_tmem63b_open", U)
entry = StretchEntry(resting=resting, opened=opened, outside=bath, inside=calcium)
parts: tuple[Component, ...] = (
    entry, Access(pool=resting).named("tmem63b_access"),
    synthesis(resting, 0.1 * U / T, source="Assume unit resting cohort replacement."),
    degradation(resting, 0.1 / T, source="Borrow TRPM1 10 T residence while closed."),
)
# Total channel includes open and resting. Each entry removes one bath Ca.
start: dict[Stock, Quantity] = {resting: 1 * U, opened: 0 * U}
