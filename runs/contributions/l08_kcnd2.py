"""Q9NZV8 RHEA:29463. Conditional Kv4.2/KChIP1 4:4 cohort.
PMC6762757 Fig 1, CHO expression: 10 µM arachidonic acid reduced
peak current by 38% and changed decay time from 88 to 37 ms. Use
these ratios for permeability and inverse closing hazard respectively,
without converting T into ms. Lipid occupancy is nondepleting.

Supply Kv4.2 alongside Kv4.3 and set both opening rates to 4/T
for a single illustrative depolarization. Compare Kv4.3 occupancy and
pump demand as free acid varies. Count four KChIP1s per assembled
channel of either type over this closed subunit pulse. Bath K gain
equals cytosolic loss for each outward passage.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l08_kcnd3 import TransientOutward, auxiliary, potassium_in, potassium_out
from runs.contributions.l11_alox12 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kv42(TransientOutward):
    source = (
        "Borrow Kv4.3 delivery and basal gating. Allow both unit "
        "assembly demands at unit partners. Assume half modulation "
        "at the measured comparison point, using 12.6 µM/U from ALOX12."
    )
    lipid: Stock = reads_amount(U)
    half = parameter((10 / 12.6) * U, within=(0.001, 1000))
    inhibition = parameter(0.76, within=(0, 1))
    acceleration = parameter(2 * (88 / 37 - 1), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(TransientOutward.auxiliary, capacity=limit * TransientOutward.auxiliary,
                   grant=proportional)
    _fraction = lipid / (lipid + half)
    inactivate = flow(source=TransientOutward.conducting, target=TransientOutward.inactive,
                      rate=TransientOutward.closure * (1 + acceleration * _fraction)
                      * TransientOutward.conducting)
    efflux = flow(source=TransientOutward.inside, target=TransientOutward.outside,
                  rate=TransientOutward.permeability * (1 - inhibition * _fraction)
                  * TransientOutward.conducting * TransientOutward.inside, publish_total=True)


pore, resting, conducting, inactive = (
    cell.stock(cytosol, name, U) for name in (
        "free_kcnd2", "resting_kv42", "open_kv42", "inactive_kv42",
    )
)
window = Kv42(pore=pore, auxiliary=auxiliary, resting=resting, conducting=conducting,
              inactive=inactive, inside=potassium_in, outside=potassium_out, lipid=acid)
parts: tuple[Component, ...] = (window,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pore, resting, conducting, inactive)}
