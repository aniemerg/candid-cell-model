"""Compare Tyr G34 input at fixed queuine against His/Asn and Asp exchange.
One guanine is displaced for each Tyr Q34 formed. Track downstream
galactosylation and charging without adding premodified input twice.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_queuine import BaseExchange, tgt, queuine, guanine
from runs.contributions.l06_qtgal import acceptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TyrExchange(BaseExchange):
    source = (
        "Reactome 99 R-HSA-6782443. Use the existing QTRT1-QTRTD1 "
        "heterodimer and Tyr-specific substrate branch feeding QTGAL. "
        "Borrow l06_queuine illustrative 1 micromolar/U, 100 s/T, "
        "0.34 micromolar Tyr tRNA and 0.26 micromolar queuine half "
        "scales. Restrict to low total carrier load since individual "
        "substrate laws share base via l05_qtman but omit enzyme crowding."
    )


unmodified = cell.stock(cytosol, "tyr_trna_g34", U)
exchange = TyrExchange(enzyme=tgt, base=queuine, substrate=unmodified,
                       modified=acceptor, displaced=guanine)
parts: tuple[Component, ...] = (exchange,)
start: dict[Stock, Quantity] = {unmodified: 0 * U}
