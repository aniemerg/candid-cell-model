"""P04201 PMID 16611642. Constitutive G alpha 11 loading in a
heterologous receptor system motivates an optional competent surface
cohort. No requirement for added ligand and no inference of direct
angiotensin binding or altered receptor expression. Borrow HCRTR2
unit encounter scale with an assumed 10% basal coupling fraction.
Retain receptor. One GDP enters the free pool for each GTP loaded
onto GNA11. Compare resting sites left for HCRTR2 and RGS3 turnover."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l11_rgs3 import active as loaded, resting
from runs.contributions.l10_cyclase import gtp, gdp


class MasConstitutive(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    coupling = parameter(0.1 / (U * U * T), nonnegative=True)
    exchange = cycle(
        rate=coupling * active * resting * gtp,
        per_cycle=[move(1, resting, loaded), move(1, gtp, gdp)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_mas1", U)
reaction = MasConstitutive(
    active=active,
    resting=resting,
    loaded=loaded,
    gtp=gtp,
    gdp=gdp,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
