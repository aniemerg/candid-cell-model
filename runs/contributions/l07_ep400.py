"""Assemble a limiting EP400 motor upstream of VPS72 and MEAF6.

Q96L91. Human TIP60 structure doi:10.1038/s41467-024-51259-z
supports one RUVBL1/2 ring and two ACTL6A on EP400. Count the
remaining remodeling partners including one ACTB as a matched set
excluding VPS72. Assume capture includes rapid import of one free
cytosolic ring equivalent. Export on release returns an intact ring.
Subunit traffic, binding order and equivalent ACTL6A encounters are
assumptions. No new activity is assigned to the isolated motor.

Instead of supplying preformed remodel_set, vary EP400 with available
VPS72, MEAF6 and HAT partners. Follow competition for RUVBL rings,
ACTL6A left for BAF and H4K16 acetylation after complete assembly.
Each retained ring holds three RUVBL1 and three RUVBL2. Count one
EP400 from docking onward and two ACTL6A from loaded motor through
intact loss. No second supply or catalytic flux for assembled KAT5.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l02_meaf6 import TipAssembly, remodel_set
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_npbaf import actl6a
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_dnaaf1 import ring
from runs.nuclear_inventory import cell, nucleus


class Ep400Contact(NucleosomeContact):
    source = "Assume 1/(U T) capture including ring transit and 2 T reversible residence before commitment."


ep400, docked, single, loaded, partners = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_ep400", "ep400_ruvbl_ring", "ep400_ring_actl6a", "ep400_ring_two_actl6a", "tip60_motor_remainder",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
parts: tuple[Component, ...] = (
    pt.synthesis(ep400, 0 * U / T, source="Optional nuclear EP400 pulse."),
    pt.degradation(ep400, 0.05 / T, source="Borrow free BICRA lifetime of 20 T."),
    Ep400Contact(reader=ep400, free=ring, bound=docked).named("ep400_ring_capture"),
    Ep400Contact(reader=docked, free=actl6a, bound=single).named("ep400_first_actl6a"),
    Ep400Contact(reader=single, free=actl6a, bound=loaded).named("ep400_second_actl6a"),
    TipAssembly(subunit=loaded, partners=partners, channel=remodel_set).named("ep400_motor_join"),
    *(RemodelerAccess(pool=s).named(f"ep400_access_{i}") for i, s in enumerate((ep400, docked, single, loaded))),
)


# EP400 (UniProt Q96L91, GO:0003682) supplies the nucleus pool read by Ep400Contact.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "EP400", ep400, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
