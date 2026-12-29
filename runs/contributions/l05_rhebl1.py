"""Q8TAI7 RHEA:19669. doi:10.1016/j.febslet.2005.07.054
supports TSC-sensitive RhebL1 signaling in cultured cells. Assume
direct GAP action and equal low-load encounter efficiency to Rheb.
Add an optional lipid-anchored cohort to recruitment demand under the
existing RRAGC ceiling. Preserve Rheb's independent control. Follow
GTP and GDP bound to the conserved pulse, with buffered water and
one released phosphate per hydrolysis. Keep membrane residency fixed.
Borrow Rheb GAP, encounter hydrolysis and exchange hazards of 1, 0.1
and 0.4 per T at unit partners. Compare cap access at fixed Rag state."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, move, share, proportional
from runs.contributions.l09_rheb import gap, gtp, gdp, phosphate_c, rag


class RhebLikeSwitch(Component):
    source = __doc__
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    turnover = parameter(0.1 / (U * T), nonnegative=True)
    stimulated = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.4 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    recruit = flow(source=soluble, target=surface,
                   rate=rag.access.recruitment * signal * soluble * loaded / (1 * U),
                   publish_total=True)
    disengage = cycle(rate=turnover * surface * loaded,
                      per_cycle=[move(1, surface, soluble), move(1, loaded, resting), form(1, pi)])
    hydrolyze = cycle(rate=stimulated * gap * loaded,
                      per_cycle=[move(1, loaded, resting), form(1, pi)])
    exchange_nucleotide = cycle(rate=exchange * resting * donor,
                                per_cycle=[move(1, resting, loaded), move(1, donor, displaced)])


loaded = cell.stock(cytosol, "rhebl1_gtp", U)
resting = cell.stock(cytosol, "rhebl1_gdp", U)
reaction = RhebLikeSwitch(
    loaded=loaded,
    resting=resting,
    gap=gap,
    donor=gtp,
    displaced=gdp,
    pi=phosphate_c,
    signal=rag.gtp,
    surface=rag.active,
    soluble=rag.soluble,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    loaded: 0 * U,
    resting: 0 * U,
}
