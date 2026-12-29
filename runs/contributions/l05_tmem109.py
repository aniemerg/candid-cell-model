"""Q9BVC6 GO:0022843 and GO:0033017. Purified MG23 in planar
bilayers (PMID 21381722) supports voltage-dependent calcium and
potassium permeability. Follow calcium only. Count complete sets of
subunits before and after assembly, avoiding an assumed oligomer size.
An optional finite SR cohort gates under a fixed permissive voltage
with maintained outward lumen-to-cytosol drive. SERCA recaptures
the released ions at the existing ATP cost. No voltage calculation.

Use 1 T assembly and opening times, with twofold faster closure to
keep most assembled sets closed. Assume half the tracer pool per T
escapes at 1 U open. Sum all channel states to recover the input."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_serca import stored


class MG23Leak(Component):
    source = __doc__
    sets: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    assembly = parameter(1 / T, nonnegative=True)
    opening = parameter(1 / T, nonnegative=True)
    closing = parameter(2 / T, nonnegative=True)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    assemble = flow(source=sets, target=closed, rate=assembly * sets)
    activate = flow(source=closed, target=opened, rate=opening * closed)
    deactivate = flow(source=opened, target=closed, rate=closing * opened)
    leak = flow(source=stored, target=calcium, rate=permeability * opened * stored, publish_total=True)


sets = cell.stock(cytosol, "sr_mg23_sets", U)
closed = cell.stock(cytosol, "sr_mg23_closed", U)
opened = cell.stock(cytosol, "sr_mg23_open", U)
reaction = MG23Leak(
    sets=sets,
    closed=closed,
    opened=opened,
    stored=stored,
    calcium=calcium,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    sets: 0 * U,
    closed: 0 * U,
    opened: 0 * U,
}
