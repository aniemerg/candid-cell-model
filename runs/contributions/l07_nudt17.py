"""Optional NUDT17 access to the existing decay-committed cap pool.

P0C025 RHEA:67484. PMID 23353937 identifies predominantly methyl-GDP
upon in vitro cap cleavage. Resolve only that product. Assume cytosolic
access to exposed caps after commitment, without assigning a physiological
surveillance recruitment mechanism. Buffer Mg, water and protons.

At 0.5 U committed RNA and equal DCP2 compare 0 and 1 U NUDT17.
Track combined decapping, XRN1 digestion and competing ENDOV fragment
clearance. Each additional cut releases one methyl-GDP and one body.
Both enzymes together can cut a given committed RNA only once.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l04_dcp2 import Decapping, body, cap
from runs.contributions.l04_smg1 import committed
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Nudt17Decapping(Decapping):
    source = "PMID 23353937. Borrow DCP2 1/(U T) dilute rate pending comparable kinetics."


active = cell.stock(cytosol, "active_cytosolic_nudt17", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = (
    Nudt17Decapping(enzyme=active, capped=committed, body=body, cap=cap),
    RemodelerAccess(pool=committed).named("committed_cap_access"),
    pt.synthesis(active, 0 * U / T, source="Optional cytosolic NUDT17 pulse."),
    pt.degradation(active, 0.1 / T, source="Borrow DCP2 illustrative 10 T lifetime."),
)


# NUDT17 (UniProt P0C025, RHEA:67484) supplies the cytosol pool read by Nudt17Decapping.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "NUDT17", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
