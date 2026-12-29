"""Sterol allocation between SOAT1, ORP2 and STARD3.

At equal ER cholesterol pulse compare 0 and 1 U contact complexes.
Include the late endosome contact fraction in the sterol balance.
This slowly exchanging fraction excludes the rapidly accessible sterol
used as an ORP1L proxy by l12_rilp. No inference about motor response.
Lipoprotein sterol also enters this fraction from NPC1 (l11_msr1).
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share,
)
from runs.contributions.l02_sc5d import cholesterol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolContact(Component):
    source = (
        "Q14849 RHEA:39747. PMID 28377464 HeLa redistribution and "
        "reconstituted STARD3-VAP sterol transfer support net ER to "
        "endosome movement during filling. Assume reversible passive "
        "exchange with equal effective capacities, no counterlipid or ATP. "
        "At unit contact abundance choose 0.2/T each way on the same "
        "illustrative timescale as basal CERT transport in l12_osbp."
    )
    complex: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    exchange = parameter(0.2 / (U * T), nonnegative=True)
    fill = flow(source=er, target=late, rate=exchange * complex * er, publish_total=True)
    return_to_er = flow(source=late, target=er, rate=exchange * complex * late, publish_total=True)


contact = cell.stock(cytosol, "late_endosome_stard3_vap", U)
late = cell.stock(cytosol, "late_endosome_contact_cholesterol", U)
transfer = SterolContact(complex=contact, er=cholesterol, late=late)
supply = synthesis(contact, 0.05 * U / T, source="Assume abundant VAP and steady assembly at unit abundance.")
loss = degradation(contact, 0.05 / T, source="Assume lifetime 20 T, long compared with transfer.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (transfer, supply, loss,
    SharedDraw(pool=late).named("cytosol_late_endosome_contact_cholesterol_shared_draw"))
start: dict[Stock, Quantity] = {contact: 1 * U, late: 0 * U}
