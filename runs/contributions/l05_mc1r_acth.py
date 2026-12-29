"""Q01726 PMID 8612494 human melanocyte measurements rank ACTH
and alpha-MSH equally. Match l08_asip association, release and Gs
exchange scales. Use the same finite ACTH bath as MC2R. For the
melanocyte comparison omit adrenal receptor input. For an adrenal
comparison set surface MC1R absent. Joint expression is illustrative.
Track occupied MC1R alongside ASIP and alpha-MSH complexes. Count
one GTP loaded, GDP displaced and beta-gamma released per exchange."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l08_asip import mc1r, trimer, active, partner, gtp, gdp
from runs.contributions.l11_mrap import ligand
from runs.contributions.l09_turnover import Access


class CorticotropinCapture(Component):
    source = __doc__
    held: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    acth: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * receptor * acth,
                 per_cycle=[move(1, receptor, held), spend(1, acth)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, receptor), form(1, acth)])
    exchange = cycle(rate=activation * held * trimer * gtp,
                     per_cycle=[move(1, trimer, active), form(1, partner), move(1, gtp, gdp)],
                     publish_extent=True)


held = cell.stock(cytosol, "mc1r_acth", U)
reaction = CorticotropinCapture(
    held=held,
    receptor=mc1r,
    acth=ligand,
    trimer=trimer,
    active=active,
    partner=partner,
    gtp=gtp,
    gdp=gdp,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=mc1r).named("mc1r_access"),
    Access(pool=ligand).named("outside_acth_access"),
)
start: dict[Stock, Quantity] = {
    held: 0 * U,
}
