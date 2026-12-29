"""Q9H7L9. PMID 26124119 supports direct HDAC1 recruitment by
SIN3A and a SUDS3-mediated dimer model with two HDACs. Select a
prepaired SUDS3 and resolve sequential loading of two SIN3A-HDAC1
units. PMID 12724404 motivates additional deacetylase activity.
Assign catalysis to HDAC1 alone. Count only the fully loaded,
recruited increment and leave partial complex activity unresolved.

Use an optional SIN3A scaffold pulse with the remaining FAM60A
complement permissive for the same slots as l07_sin3a. This is a
docking hypothesis. Compare SUDS3 availability at fixed new scaffold
and HDAC1. Follow HDAC1 remaining for DNMT3A and H3K27ac for YEATS4.
Count one HDAC1 per pair and half-loaded state, two per complete
or retained dimer. Each retained complex holds one effective slot.
Reuse existing HDAC1 supply, SUMO disposal and substrate allocation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sin3a import eligible, acetylated, unmarked
from runs.contributions.l07_sin3b import Sin3bErasure, acetate
from runs.nuclear_inventory import cell, nucleus


class Sin3Contact(NucleosomeContact):
    source = "Assume 1/(U T) encounters and 2 T dwell for all stages as for SIN3A docking."


class DimerErasure(Sin3bErasure):
    source = (
        "Borrow SIN3B H3K27ac nucleosome rate scaled to NuRD from "
        "eLife 57663 Table 1, as for SIN3A. Assume one accessible "
        "active site at a time per docked dimer, buffered water and "
        "one acetate per hydrolysis."
    )


scaffold, pair, dimer, half, complete, retained = (
    cell.stock(nucleus, "suds3_" + key, U) for key in
    ("sin3a_scaffold", "sin3a_hdac1", "dimer", "one_arm", "two_arms", "retained")
)
parts: tuple[Component, ...] = (
    Sin3Contact(reader=scaffold, free=hdac, bound=pair).named("suds3_hdac_capture"),
    Sin3Contact(reader=dimer, free=pair, bound=half).named("suds3_first_arm"),
    Sin3Contact(reader=half, free=pair, bound=complete).named("suds3_second_arm"),
    Sin3Contact(reader=complete, free=eligible, bound=retained).named("suds3_dock"),
    *(RemodelerAccess(pool=s).named("suds3_access_" + label)
      for label, s in (("pair", pair), ("half", half), ("complete", complete))),
    DimerErasure(catalyst=retained, substrate=acetylated, available=unmarked, product=acetate),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (scaffold, pair, dimer, half, complete, retained)}
