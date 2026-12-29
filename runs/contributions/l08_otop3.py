"""Q7RTS5 RHEA:34979. PMC9348849 Fig 4, mouse OTOP3 versus
OTOP1 activation at pH 5.5, 1098 versus 142.7 ms. Use only this
relative delay as a human proxy. MCT1 proton equivalents are a
buffered stock with no direct pH scale. Model just a rising external
acid episode. Recorded washout times do not establish closing rates.

Compare NHE1 exchange at matched positive external acid excess with
ready or already open channels. Count intact dimers over a stable
brief protein pulse. Each passing proton equivalent leaves bath
and joins cytosol. No other ions move through the pore.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_mct1 import h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OtopThree(Component):
    source = (
        "At 1 U external acid excess set a reference OTOP1-like "
        "activation time to 0.25 T as for fast Kv opening. Scale by "
        "the measured time ratio. Use the excess as a local stimulus "
        "proxy over a short inward interval with near-fixed internal "
        "buffer. Match TALK2 maximal permeability at zero voltage."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    activation = parameter((4 * 142.7 / 1098) / (U * T), nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _excess = downhill.of(external, internal)
    activate = flow(source=ready, target=opened, rate=activation * ready * _excess)
    entry = flow(source=external, target=internal, rate=permeability * opened * _excess, publish_total=True)


ready = cell.stock(cytosol, "surface_otop3_ready", U)
opened = cell.stock(cytosol, "surface_otop3_open", U)
parts: tuple[Component, ...] = (OtopThree(ready=ready, opened=opened, internal=h_in, external=h_out),)
start: dict[Stock, Quantity] = {ready: 0 * U, opened: 0 * U}
