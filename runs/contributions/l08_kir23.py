"""P48050 RHEA:29463. PMID 10200419, oocyte single-channel
recordings, supports inhibition by intracellular and extracellular
acidification. Represent direction only. The shared proton equivalents
are buffer proxies and cannot recover experimental pH or conductance.

Compare Na/K pump recovery after the same K imbalance with and without
LIN7A retention. Only free and retained surface channels conduct.
Assume one intact tetramer per l08_lin7a channel unit. The existing
trafficking cohort owns all channel states. Each transfer preserves
the summed potassium amount.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_lin7a import surface, retained
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_nak import potassium_in, potassium_out


class KirTwoThree(Component):
    source = (
        "Assume equal surface activities, two independent inhibitory "
        "signals at 1 U reference, permissive lipid and equal volumes "
        "at zero voltage. Match Kir7.1 inward permeability at reference "
        "protons and assume 10% residual outward permeability."
    )
    mobile: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    maximum = parameter(0.4 / (U * T), nonnegative=True)
    residual = parameter(0.1, within=(0, 1))
    _gate = (1 * U) / (1 * U + hi) * (1 * U) / (1 * U + ho)
    _rate = maximum * (mobile + held) * _gate
    enter = flow(source=ko, target=ki, rate=_rate * downhill.of(ko, ki), publish_total=True)
    leave = flow(source=ki, target=ko, rate=residual * _rate * downhill.of(ki, ko), publish_total=True)


route = KirTwoThree(mobile=surface, held=retained, ki=potassium_in, ko=potassium_out, hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
