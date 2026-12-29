"""Optional KCNT2 homotetramers sense the same sodium handled by Na/K ATPase.

Subunits + four times (closed + open) conserves channel protein. Sodium
gates but is not consumed. A short imposed outward K drive transfers ions
into the pump's outside reservoir, without predicting membrane voltage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_nak import sodium_in, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlickChannel(Component):
    source = (
        "Q6UVM3 row 494155 IDA. PMC6740956 expressed Slick patch data, "
        "intracellular Na EC50 89 mM. Assume a local 10 mM per U map, "
        "half-opening at 8.9 U. Simplify Hill slope 1.4 to one. Hold "
        "chloride and nucleotide modulation at reference conditions. "
        "Assume rapid 0.25 T gate relaxation at midpoint relative to "
        "1 T assembly from prematched subunit sets. Use l11_chrne K "
        "permeability scale. Ignore new synthesis over the pulse."
    )
    subunits: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    assembly = parameter(1 / T, nonnegative=True)
    closing = parameter(2 / T, nonnegative=True)
    midpoint = parameter(8.9 * U, within=(0.001, 1000))
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=0.25 * assembly * subunits, per_cycle=[spend(4, subunits), form(1, closed)],
    )
    gate = flow(source=closed, target=opened, rate=closing * closed * sodium / midpoint)
    relax = flow(source=opened, target=closed, rate=closing * opened)
    release = flow(
        source=inside, target=outside, rate=permeability * opened * inside, publish_total=True,
    )


subunits = cell.stock(cytosol, "kcnt2_subunits", U)
closed = cell.stock(cytosol, "closed_kcnt2", U)
opened = cell.stock(cytosol, "open_kcnt2", U)
channel = SlickChannel(
    subunits=subunits, closed=closed, opened=opened,
    sodium=sodium_in, inside=potassium_in, outside=potassium_out,
)
parts: tuple[Component, ...] = (channel,)
start: dict[Stock, Quantity] = {subunits: 0 * U, closed: 0 * U, opened: 0 * U}
