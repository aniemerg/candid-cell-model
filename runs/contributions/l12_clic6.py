"""Q96NY7 IDA 623984. PMID 37838179, patch clamp of expressed
CLIC6 and mouse lung epithelial cells, supports chloride permeability
and gating sensitive to pH and redox. Consider only a surface-localized
cohort under fixed conditions. Unknown pore stoichiometry is absorbed
into conductance per incorporated protein equivalent.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_u1 import vacant
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChlorideLeak(Component):
    source = (
        "Assume stable insertion on a 2 T scale, unbiased gating faster "
        "than insertion. Equal effective volumes and zero voltage make "
        "concentration difference proportional to stock difference. Use "
        "vacant for the positive part in each direction. One open U gives "
        "0.2 U/T at the initial 3:1 amounts. No direct ATP use."
    )
    soluble: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    insertion = parameter(0.5 / T, nonnegative=True)
    opening = parameter(2 / T, nonnegative=True)
    closure = parameter(2 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    assemble = flow(source=soluble, target=closed, rate=insertion * soluble)
    activate = flow(source=closed, target=opened, rate=opening * closed)
    close = flow(source=opened, target=closed, rate=closure * opened)
    influx = flow(source=outside, target=inside, publish_total=True,
                  rate=permeability * opened * vacant.of(outside, inside))
    efflux = flow(source=inside, target=outside, publish_total=True,
                  rate=permeability * opened * vacant.of(inside, outside))


soluble, closed, opened = (cell.stock(cytosol, "clic6_" + s, U) for s in ("soluble", "closed", "open"))
channel = ChlorideLeak(soluble=soluble, closed=closed, opened=opened,
                       inside=chloride_in, outside=chloride_out)
parts: tuple[Component, ...] = (channel,)
# Supply soluble CLIC6 in the SLC6A14 pulse. No channel turnover over 4 T.
start: dict[Stock, Quantity] = {soluble: 0 * U, closed: 0 * U, opened: 0 * U}
