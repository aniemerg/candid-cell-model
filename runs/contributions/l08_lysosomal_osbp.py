"""Resolve the lysosome-directed limb of MAR01917 at ER contacts.

NPC2 and NPC1 already handle lysosomal export. For inward delivery
use OSBP and the exchangeable sterol pool that feeds LYCHOS. Vary
lysosomal PI4P and compare free GATOR1 and ER phosphate recovery.
Count one sterol at either membrane or in each LYCHOS complex and
one PI4P returned to ER per sterol delivered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l05_orp6 import er_pi4p
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l11_msr1 import sterol
from runs.contributions.l12_osbp import contact
from runs.nuclear_inventory import cell


class LysosomeDelivery(Component):
    source = (
        "doi:10.1038/s41556-019-0391-5 mammalian ER-lysosome "
        "VAP-OSBP sterol delivery. Assume a 1:1 PI4P counterflow "
        "as for reconstituted OSBP (PMID 24209621). Use existing "
        "VAPA-OSBP scaffold in the low-occupancy limit. Assume "
        "0.2/T at unit inputs as for Golgi delivery, rapid sterol "
        "mixing and maintained forward drive by ER SAC1."
    )
    scaffold: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    recipient: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * U * T), nonnegative=True)
    deliver = cycle(
        rate=activity * scaffold * donor * counter,
        per_cycle=[move(1, donor, recipient), move(1, counter, returned)], publish_extent=True,
    )


pip = cell.stock(lysosome, "limiting_membrane_pi4p", U)
parts: tuple[Component, ...] = (
    LysosomeDelivery(scaffold=contact, donor=cholesterol, recipient=sterol, counter=pip, returned=er_pi4p),
)
start: dict[Stock, Quantity] = {pip: 0 * U}
