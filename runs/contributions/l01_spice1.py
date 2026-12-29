"""Aurora-dependent SPICE1 recruitment to mitotic spindle polymer.

Q8N0Z3, PMID 20736305 supports spindle localization and function.
PMID 30485161 reports Aurora A/B transfer in vitro and reduced
spindle localization without Aurora activity. Select TPX2-bound
Aurora A for the pulse. Use a separate input outside centrioles,
without requiring modification at centrioles.

Compare availability to cortical motors and EML4 at matched active
kinase and varied SPICE1 supply. Count one phosphate in each marked
and localized state, one polymerized dimer in each contact. A contact
represents an occupied footprint without implying direct recognition.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_fscn1 import FascinMark
from runs.contributions.l01_tacc3 import active, atp_c, adp_c
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_ift74 import polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleMark(FascinMark):
    source = (
        "Borrow TACC3 low-load 1/(U² T) transfer. Collapse the "
        "multisite response to one effective phosphate without reset."
    )


class SpindleFootprint(TransContact):
    source = (
        "Assume only marked SPICE1 recruits during this pulse. "
        "Borrow EML4 1/(U T) capture and 2 T residence."
    )


free, marked, local = states = tuple(cell.stock(cytosol, label, U) for label in (
    "spindle_mobile_spice1", "aurora_marked_spice1", "spindle_lattice_spice1",
))
parts: tuple[Component, ...] = (
    SpindleMark(kinase=active, free=free, marked=marked, atp=atp_c, adp=adp_c)
    .named("spice1_aurora_mark"),
    SpindleFootprint(receptor=marked, sites=polymer, occupied=local).named("spice1_lattice"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
