"""A trans-Golgi NCKX5 pulse competes for cytosolic ions.

Supply transporter, Golgi sodium and cytosolic calcium in this optional
pigment-cell context. Four sodium equivalents return to cytosol per net
calcium and potassium delivered. Follow l10_nak pump demand and calcium
left for l03_uniporter. No pigment output or organelle voltage inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import sodium_in, potassium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiIonExchange(Component):
    source = (
        "R03 Q71RS6 GO:0008273 (IEA), GO:0005802. PMID 18166528, "
        "partial trans-Golgi localization in human epidermal melanocytes "
        "and heterologous exchanger activity. Borrow 4:1:1 coupling from "
        "rod exchange work (PMID 2537471), not a measured Golgi ratio. "
        "Use reversible low-occupancy mass action, equal reference volumes "
        "and negligible voltage bias. At 4 U sodium, 2 U potassium and "
        "1 U calcium, match the NCX1 estimate of 0.1 cycle U/T per U "
        "carrier. Membrane charge compensation implicit."
    )
    active: Stock = reads_amount(U)
    na_c: Stock = reads_amount(U)
    na_g: Stock = reads_amount(U)
    ca_c: Stock = reads_amount(U)
    ca_g: Stock = reads_amount(U)
    k_c: Stock = reads_amount(U)
    k_g: Stock = reads_amount(U)
    activity = parameter((0.1 / 512) / (U * U * U * U * U * U * T), nonnegative=True)
    _forward = na_g * na_g * na_g * na_g * ca_c * k_c
    _reverse = na_c * na_c * na_c * na_c * ca_g * k_g
    deliver = cycle(
        rate=activity * active * _forward,
        per_cycle=[move(4, na_g, na_c), move(1, ca_c, ca_g), move(1, k_c, k_g)],
        publish_extent=True,
    )
    return_ions = cycle(
        rate=activity * active * _reverse,
        per_cycle=[move(4, na_c, na_g), move(1, ca_g, ca_c), move(1, k_g, k_c)],
        publish_extent=True,
    )


# As for l11_copii, Golgi-side stocks have location tags under cytosol.
carrier = cell.stock(cytosol, "trans_golgi_nckx5", U)
na = cell.stock(cytosol, "golgi_sodium", U)
ca = cell.stock(cytosol, "golgi_calcium", U)
k = cell.stock(cytosol, "golgi_potassium", U)
exchange = GolgiIonExchange(
    active=carrier, na_c=sodium_in, na_g=na, ca_c=calcium, ca_g=ca, k_c=potassium_in, k_g=k,
)
supply = synthesis(carrier, 0 * U / T, source="No new transporter during a short pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow NCX1 illustrative 10 T residence.")
parts: tuple[Component, ...] = (exchange, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, na, ca, k)}
