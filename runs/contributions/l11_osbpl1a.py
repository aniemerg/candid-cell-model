"""At matched RILP-ORP1L, RAB7-GTP and ER VAPA, vary cholesterol.
Compare late endosome positioning with competing OSBP recruitment.
Each contact retains one VAPA, one scaffold and one GTP-bearing Rab.
No GTP hydrolysis assigned to the contact. l09_orp1l_egress reads it
for sterol transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_vapa_contact import vapa
from runs.contributions.l12_rilp import cholesterol, rab7, scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OrpContact(Component):
    source = (
        "Q9BXW6 long isoform, PMID 19564404 low sterol exposes a "
        "VAP-binding state of ORP1L on Rab7-RILP endosomes. Select "
        "VAPA. Leave motor dissociation to l12_rilp. Here resolve "
        "persistence of the motor-free contact, assuming that this "
        "state precludes immediate motor rebinding and protects Rab7 "
        "from GAPs. Reuse the accessible cholesterol proxy, 1 U half "
        "response and 1 T encounter as in VAPA-OSBP at unit partners. "
        "Assume a 1 T residence matching low-sterol motor release."
    )
    receptor: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    sensitivity = parameter(1 / U, nonnegative=True)
    tether = cycle(rate=association * receptor * sensor * rab / (1 + sensitivity * sterol),
                   per_cycle=[move(1, sensor, contact), spend(1, receptor), spend(1, rab)],
                   publish_extent=True)
    detach = cycle(rate=escape * contact,
                   per_cycle=[move(1, contact, sensor), form(1, receptor), form(1, rab)])


contact = cell.stock(cytosol, "er_vapa_orp1l_rilp_rab7_gtp", U)
parts: tuple[Component, ...] = (
    OrpContact(receptor=vapa, sensor=scaffold, rab=rab7, sterol=cholesterol, contact=contact),
)
start: dict[Stock, Quantity] = {contact: 0 * U}
