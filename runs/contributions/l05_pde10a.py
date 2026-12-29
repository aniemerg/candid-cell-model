"""Q9Y233 PMID 10373451. Human PDE10A in COS-7 cells showed
reciprocal competition, Km of 0.26 and 7.2 micromolar for cAMP and
cGMP and nearly double Vmax for cGMP. Use the same illustrative
0.52 micromolar per U as PDE11A1 in this fixed cytosol, with 1/T
cAMP turnover. Treat as a conditional pulse of active enzyme with
water and pH buffered. Ignore regulatory domain kinetics."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_cyclase import cgmp
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import amp


class PDE10Competition(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    camp: Stock = reads_amount(U)
    cgmp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    km_a = parameter(0.5 * U, within=(0.001, 1000))
    km_g = parameter((7.2 / 0.52) * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * active / (1 + camp / km_a + cgmp / km_g)
    adenylate = flow(source=camp, target=amp, rate=_available * camp / km_a,
                     publish_total=True)
    guanylate = flow(source=cgmp, target=gmp, rate=2 * _available * cgmp / km_g,
                     publish_total=True)


active = cell.stock(cytosol, "active_pde10a", U)
reaction = PDE10Competition(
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
