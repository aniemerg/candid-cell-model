"""TUBA8 at mixed ends. Q9NY65, PMC2775839 Fig. 5 shows incorporation
of tagged alpha8 into cellular microtubules, reportedly less efficient
than alpha1. Use a dilute, assembly-competent alpha8/beta-GTP fraction
as input. Its abundance is unknown. Assume the competent subset shares
TUBA1C kinetics and KRIT1 access after burial. No alpha8 acetylation
or tyrosine cycle implied. As for TUBA1B, hydrolyze the adjacent beta
nucleotide only (PMID 34996871).

Substitute alpha8 dimers for part of soluble at fixed total. They compete
with IFT74 cargo for growth at TUBA1B tips but are unavailable to the
generic cargo loader until explicitly modeled. Count one alpha8 in each
mixed interface, the labeled tip, free tracer and cumulative burial.bury.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_krit_tracks import sites
from runs.contributions.l12_tuba1b import tip
from runs.contributions.l12_tuba1c import MixedInterface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


tracer, labeled, forward, reverse = (
    cell.stock(cytosol, name, U) for name in (
        "tuba8_gtp_dimer", "tuba8_terminal", "tuba1b_then_8", "tuba8_then_1b",
    )
)
addition = MixedInterface(old=tip, incoming=tracer, pair=forward, new=labeled,
                          mature=sites, pi=phosphate_c).named("add_tuba8")
burial = MixedInterface(old=labeled, incoming=soluble, pair=reverse, new=tip,
                        mature=sites, pi=phosphate_c).named("bury_tuba8")
parts: tuple[Component, ...] = (addition, burial)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tracer, labeled, forward, reverse)}
