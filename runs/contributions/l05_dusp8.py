"""Q13202 RHEA:10684. PMID 22100391 supports JNK-directed
M3/6 activity in vitro. Assume an accessible cytosolic fraction and
the DUSP16 model's tyrosine-first order, with buffered water and
one phosphate per event. Combine both substrates at one site with
equal illustrative 1 U midpoints and 1/T maximal turnover. Compare
MARCKSL1 marking and MKK4 demand for primed JNK. Existing DUSP16
allocation covers both states."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l11_dusp16 import jnk, primed, unmarked, phosphate_c


class JnkCompetition(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _hazard = turnover * active / (half + dual + mono)
    tyrosine = cycle(rate=_hazard * dual, per_cycle=[move(1, dual, mono), form(1, pi)],
                     publish_extent=True)
    threonine = cycle(rate=_hazard * mono, per_cycle=[move(1, mono, bare), form(1, pi)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_cytosolic_dusp8", U)
reaction = JnkCompetition(
    active=active,
    dual=jnk,
    mono=primed,
    bare=unmarked,
    pi=phosphate_c,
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
