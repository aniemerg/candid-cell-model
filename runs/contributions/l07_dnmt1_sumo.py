"""SUMO1-modified DNMT1 competes for UHRF1-marked histones.

R-HSA-4655431 and PMID 19450230 report increased methylase activity
in vitro and on chromatin. Carry the direction over to the K142me1
cohort. Assume a single transfer by SUMO1-loaded UBC9, unchanged
H3 recognition and a provisional 50% gain, with no identified E3
requirement. Follow a short pulse before SUMO removal or clearance
of modified DNMT1. Only unmodified protein enters PHF20L1 and DCAF5
routes here. Compare equal charged E2 with transfer enabled and gain
set to 1 versus 1.5 to separate catalysis from this partition effect.

Include both modified states in DNMT1 and SUMO1 totals. Each recruited
reader also carries one H3 tail with two ubiquitins. Both reader forms
consume the same hemi dyads supplied by DNMT3B and one SAM per dyad.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l07_dnmt1 as dna, l07_kmt2a as donor, l09_uhrf1 as h
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import cell, nucleus


class DNMT1Conjugation(Component):
    source = "R-HSA-4655431. Assume one transfer per T at unit enzyme and substrate."
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * loaded * reader,
                     per_cycle=[move(1, loaded, spent), move(1, reader, modified)], publish_extent=True)


class EnhancedMaintenance(Component):
    source = "PMID 19450230. Scale the same dilute maintenance law at matched occupancy."
    bound: Stock = reads_amount(U)
    hemi: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    gain = parameter(1.5, nonnegative=True)
    methylate = cycle(
        rate=gain * dna.maintenance.activity * bound * hemi * sam,
        per_cycle=[move(1, hemi, full), move(1, sam, sah)], publish_extent=True,
    )


modified = cell.stock(nucleus, "sumo1_dnmt1_k142me1", U)
bound = cell.stock(nucleus, "sumo1_dnmt1_h3_two_ub", U)
start: dict[Stock, Quantity] = {modified: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = (
    DNMT1Conjugation(loaded=charged, spent=free, reader=h.exposed, modified=modified),
    RemodelerAccess(pool=h.dual).named("h3_two_ub_access"),
    h.Recruitment(marked=h.dual, reader=modified, occupied=bound).named("recruit_sumo1_dnmt1"),
    RemodelerAccess(pool=dna.hemi).named("hemimethylated_cpg_access"),
    EnhancedMaintenance(bound=bound, hemi=dna.hemi, full=dna.full, sam=donor.sam, sah=donor.sah),
)
