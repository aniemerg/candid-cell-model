"""Q9HCR9, RHEA:16957. Use one recombinant human PDE11A1 assay
(PMID 10725373) with similar Vmax and Km 1.04 and 0.52 micromolar
for cAMP and cGMP respectively. Borrow only the ratio, setting cGMP
Km to 1 U in a fixed cytosolic volume. Assume mutually exclusive
occupancy and equal 1/T turnover with water and pH buffered. Optional
isoform pulse diverts cyclic signals into AMP and the GUK1 substrate."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_cyclase import cgmp
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import amp


class DualHydrolase(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    camp: Stock = reads_amount(U)
    cgmp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    km_a = parameter(2 * U, within=(0.001, 1000))
    km_g = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * active / (1 + camp / km_a + cgmp / km_g)
    adenylate = flow(source=camp, target=amp, rate=_available * camp / km_a,
                     publish_total=True)
    guanylate = flow(source=cgmp, target=gmp, rate=_available * cgmp / km_g,
                     publish_total=True)


active = cell.stock(cytosol, "active_pde11a1", U)
reaction = DualHydrolase(
    active=active,
    camp=camp,
    cgmp=cgmp,
    amp=amp,
    gmp=gmp,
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
