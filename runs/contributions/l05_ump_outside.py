"""MAR08487 RHEA:29360. Optional extracellular UMP supplies CNT3 and CNT1.
Human CD73 substrate panel PMC8677862. Borrow the AMP midpoint from
l10_nt5e (10.5 micromolar at 1 mM/U) and assume 1/T each for dissociation
and cleavage. Sequester occupied sites from other substrates and shedding.
Rapid competitors in l10_nt5e are unresolved during UMP capture. Buffered
water. Each cleaved nucleotide adds one bath uridine and phosphate."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l10_nt5e import active, phosphate
from runs.contributions.l11_cnt3 import bath
from runs.contributions.l09_turnover import Access


class SurfaceUridylate(Component):
    source = __doc__
    ump: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    uridine: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=(off + turnover) * free * ump / (0.0105 * U),
                 per_cycle=[spend(1, free), spend(1, ump), form(1, held)], publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(1, free), form(1, ump)], publish_extent=True)
    cleave = cycle(rate=turnover * held,
                   per_cycle=[spend(1, held), form(1, free), form(1, pi), form(1, uridine)],
                   publish_extent=True)


ump = cell.stock(cytosol, "ump_outside", U)
held = cell.stock(cytosol, "surface_nt5e_ump", U)
reaction = SurfaceUridylate(
    ump=ump,
    held=held,
    free=active,
    pi=phosphate,
    uridine=bath,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=active).named("free_nt5e_access"),
    Access(pool=held).named("nt5e_ump_access"),
)
start: dict[Stock, Quantity] = {
    ump: 0 * U,
    held: 0 * U,
}
