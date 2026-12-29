"""Human-GEM 2.2.0 MAR02220. Human SLC25A1 (UniProt A0ACI8RQR6)
lists succinate as a weaker counter-substrate. Match l03_slc25a1
buffered pH and equal effective volumes, with one proton accompanying
citrate. Collapse alternating access to complete exchanges only.

Matrix succinate from SUCLA2 can support return of SLC13A2 citrate
to aconitase. Cytosolic BBOX1 product can instead support citrate
export. Both directions conserve each acid across the two pools.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_bbox1 import succinate as succinate_c
from runs.contributions.l03_slc25a1 import active, citrate, citrate_c
from runs.contributions.l03_tmlhe import succinate as succinate_m


class SuccinateExchange(Component):
    source = (
        "Assume dilute, symmetric exchange with 0.1/T passage at unit "
        "carrier and counter-substrate, one fifth the assumed malate "
        "rate to represent weak transport. No measured ratio implied. "
        "Match matrix citrate allocation at one pool per T."
    )
    carrier: Stock = reads_amount(U)
    cm: Stock = reads_amount(U)
    cc: Stock = reads_amount(U)
    sm: Stock = reads_amount(U)
    sc: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(cc, capacity=ceiling * cc, grant=proportional)
    inward = cycle(rate=activity * carrier * cc * sm,
                   per_cycle=[move(1, cc, cm), move(1, sm, sc)], publish_extent=True)
    outward = cycle(rate=activity * carrier * cm * sc,
                    per_cycle=[move(1, cm, cc), move(1, sc, sm)], publish_extent=True)


route = SuccinateExchange(carrier=active, cm=citrate, cc=citrate_c, sm=succinate_m, sc=succinate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
