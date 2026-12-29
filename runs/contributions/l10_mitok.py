"""Assembled mitochondrial K channels compete for respiratory drive.

R03 Q96ER9 IDA 608078 and 608082. PMID 31435016, reconstituted MITOK
and MITOSUR, supports ATP inhibition when the regulatory partner is present.
Represent matched pore and regulator sets, not individual oligomer counts.
Consider only this regulated channel population. The free pore stock denotes
assembly-ready material, not a conducting membrane pore.

Follow a short pulse before significant K return. Matrix gain equals entry
extent. Each K+ draws one unit from the shared electrical approximation in
l03_uniporter, leaving less for ATP synthase. Assume rapid outer membrane
passage and use cytosolic ATP as the accessible inhibitory signal. No ATP
consumption by gating, no prediction of membrane voltage or cell volume.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import potassium_in
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MitochondrialPotassiumEntry(Component):
    source = (
        "Assume irreversible assembly over 4 T, no new subunits and rapid "
        "gating with half inhibition at 1 U ATP. At 1 U assembled and 2 U "
        "cytosolic potassium assume 10% of available drive requested per T "
        "without inhibition. Rates and starts synthetic."
    )
    pore: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    permeability = parameter(0.05 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=association * pore * regulator,
        per_cycle=[spend(1, pore), spend(1, regulator), form(1, channel)],
    )
    influx = cycle(
        rate=permeability * channel * cytosolic * drive / (1 + inhibition * signal),
        per_cycle=[move(1, cytosolic, retained), spend(1, drive)], publish_extent=True,
    )


mitok = cell.stock(matrix, "ccdc51_pore_sets", U)
mitosur = cell.stock(matrix, "abcb8_regulator_sets", U)
assembled = cell.stock(matrix, "regulated_mitokatp", U)
potassium = cell.stock(matrix, "potassium", U)
entry = MitochondrialPotassiumEntry(
    pore=mitok, regulator=mitosur, channel=assembled, signal=atp_c,
    cytosolic=potassium_in, retained=potassium, drive=gradient,
)
parts: tuple[Component, ...] = (entry,)
# Begin before assembly and count newly imported potassium only.
start: dict[Stock, Quantity] = {mitok: 1 * U, mitosur: 1 * U, assembled: 0 * U, potassium: 0 * U}
