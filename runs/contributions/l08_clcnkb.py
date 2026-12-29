"""P51801 RHEA:29823. Renal basolateral ClC-Kb with barttin.
PMIDs 11734858 and 12111250 support accessory-dependent function.
PMC3059957 summarizes roughly twofold current enhancement from
0 to 5 mM external calcium in oocytes. Borrow the direction and
twofold scale without mapping the shared Ca amount to millimolar.

At fixed pore chains vary barttin and compare basolateral NKCC1
exchange. Use a single serosal bath. Count two ClC-Kb chains and
assume two barttin per surface unit, without assigning a measured
accessory stoichiometry. Chloride transfers conserve both sides
together and do not spend the external calcium signal.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RenalChloride(Component):
    source = (
        "Assume stable partner pulses. Pool assembly, sorting and "
        "activation over 1 T at one set of chains. Equal volumes, "
        "zero voltage, rapid external Ca modulation with 1 U midpoint. "
        "Match saturated GABA channel permeability at unit protein."
    )
    chain: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    basal = parameter(0.5 / (U * T), nonnegative=True)
    _rate = basal * channel * (1 + calcium / (1 * U + calcium))
    deliver = cycle(rate=assembly * chain * accessory,
                    per_cycle=[spend(2, chain), spend(2, accessory), form(1, channel)],
                    publish_extent=True)
    enter = flow(source=outside, target=inside, rate=_rate * downhill.of(outside, inside),
                 publish_total=True)
    leave = flow(source=inside, target=outside, rate=_rate * downhill.of(inside, outside),
                 publish_total=True)


chain = cell.stock(cytosol, "available_clcnkb", U)
barttin = cell.stock(cytosol, "available_barttin", U)
channel = cell.stock(cytosol, "basolateral_clcnkb_barttin", U)
route = RenalChloride(chain=chain, accessory=barttin, channel=channel, calcium=bath,
                      inside=chloride_in, outside=chloride_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {chain: 0 * U, barttin: 0 * U, channel: 0 * U}
