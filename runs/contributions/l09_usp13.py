"""R-HSA-6781779. PMID 21962518, mammalian cell studies link
USP13 and USP10 to Beclin1 stability. Supply tagged USP10 and
a preassembled class III PI3K initiation set tagged on BECN1 only.
Assume these marks prevent G3BP1 binding or ULK1 priming until
edited. Count all four subunits throughout the latter route.
Retain unedited material outside the active pool during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l05_granule import usp10
from runs.contributions.l09_ulk import site
from runs.contributions.l09_usp21 import Usp21Hydrolysis
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Usp13Capture(InhibitorBinding):
    source = "Assume one site per USP13, 1 T unit encounters and 2 T residence for either client."


class Usp13Cleavage(Usp21Hydrolysis):
    source = "Borrow 1/T cleavage from USP21, water buffered. One detached package per complex."


active, complex_ub, usp10_ub, held_b, held_u, packages = (cell.stock(cytosol, key, U) for key in (
    "active_usp13", "ub_becn1_atg14_sets", "tagged_usp10", "usp13_ub_becn1_atg14",
    "usp13_ub_usp10", "usp13_released_packages"))
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional cytosolic USP13 pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T USP2a lifetime."),
    Access(pool=active).named("free_usp13_access"),
    *(part for key, substrate, held, product in (
        ("becn1", complex_ub, held_b, site), ("usp10", usp10_ub, held_u, usp10),
    ) for part in (
        Access(pool=held).named("usp13_held_" + key),
        Usp13Capture(inhibitor=active, partner=substrate, bound=held).named("usp13_bind_" + key),
        Usp13Cleavage(occupied=held, enzyme=active, site=product, returned=packages).named("usp13_edit_" + key),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, complex_ub, usp10_ub, held_b, held_u, packages)}


# USP13 (UniProt Q92995) supplies the cytosol pool read by Usp13Capture.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "USP13", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
