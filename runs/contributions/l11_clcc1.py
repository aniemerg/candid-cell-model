"""Optional ER chloride equilibration in the SERCA2b context.

Use the existing ER calcium pool as an inhibitory signal. Each chloride
transfer conserves ER plus cytosolic tracer. Plasma membrane cotransport
reads the cytosolic side. No direct ATP cost for channel permeation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l11_tmem64 import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ErChloride(Component):
    source = (
        "Q96S66 row 631273 IDA. doi:10.1038/s41422-023-00798-z mouse "
        "CLCC1 bilayer currents support calcium inhibition. Borrow the "
        "direction only for human ER. Count complete subunit sets without "
        "fixing oligomer order. Assume 1 T maturation then reversible "
        "gating, with open fraction 1/2 at 1 U luminal Ca. ER lipids "
        "permissive. Approximate zero voltage and ER volume one tenth "
        "cytosol as in the SNAT10 lumen example. Set 1 T ER clearance "
        "at 1 U open channels. No obligatory coupling to calcium flux."
    )
    precursor: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    assembly = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / T, nonnegative=True)
    inhibition = parameter(1 / (U * T), nonnegative=True)
    clearance = parameter(1 / (U * T), nonnegative=True)
    assemble = flow(source=precursor, target=closed, rate=assembly * precursor)
    gate = flow(source=closed, target=opened, rate=activation * closed)
    inhibit = flow(source=opened, target=closed, rate=inhibition * calcium * opened)
    release = flow(source=lumen, target=cyt, rate=clearance * opened * lumen, publish_total=True)
    refill = flow(source=cyt, target=lumen, rate=0.1 * clearance * opened * cyt, publish_total=True)


precursor = cell.stock(cytosol, "unassembled_clcc1_sets", U)
closed = cell.stock(cytosol, "closed_clcc1", U)
opened = cell.stock(cytosol, "open_clcc1", U)
lumen = cell.stock(cytosol, "er_lumen_chloride", U)
channel = ErChloride(
    precursor=precursor, closed=closed, opened=opened, calcium=stored, cyt=chloride_in, lumen=lumen,
)
parts: tuple[Component, ...] = (channel,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, closed, opened, lumen)}
