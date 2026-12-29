"""CHRONO competes with productive cofactor loading at PER2 and DBP.

Q8N365. PMCID PMC3988004 Fig 3 detected endogenous CHRONO at both
promoters in mouse NIH3T3 cells. DOI 10.1371/journal.pbio.1001840
Fig 6 found reduced BMAL1-CBP association. Transfer this competition
to human CLOCK footprints with permissive HDAC activity. Local
acetylation is unresolved, so no global histone marks are removed.

At fixed CLOCK and CREBBP, adding CIART can reduce DBP transcription
and the PER2 share of PER output. Count each blocked template once,
with one CIART and either two (PER2) or one (DBP) CLOCK-BMAL1 dimer.
One CHRONO is assumed sufficient to block tandem cofactor loading.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_dbp as db, l07_per2 as per
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ChronoBinding(BAF45Binding):
    source = "Borrow DBP cofactor 1 T encounter at unit inputs and 2 T residence."


chrono = cell.stock(nucleus, "ciart", U)
per_block = cell.stock(nucleus, "per2_two_clock_bmal1_ciart", U)
db_block = cell.stock(nucleus, "dbp_clock_bmal1_ciart", U)
start: dict[Stock, Quantity] = {chrono: 0 * U, per_block: 0 * U, db_block: 0 * U}
parts: tuple[Component, ...] = (
    synthesis(chrono, 0.05 * U / T, source="Assume tonic nuclear delivery for 0.2 U unbound reference, phase unresolved."),
    degradation(chrono, 0.25 / T, source="Borrow DBP 4 T free lifetime, bound protein protected."),
    RemodelerAccess(pool=chrono).named("ciart_access"),
    ChronoBinding(scaffold=per.clock, partner=chrono, assembled=per_block).named("ciart_per2"),
    ChronoBinding(scaffold=db.docked, partner=chrono, assembled=db_block).named("ciart_dbp"),
)
