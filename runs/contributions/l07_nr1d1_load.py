"""Complete the NR1D1 promoter already feeding REV-ERBα translation.

Reactome R-HSA-9923010 uses two competent CLOCK:BMAL1 dimers
(BMAL1 S90, CLOCK T451/T461) with KMT2A and CREBBP. Triqueneaux
et al. (PMC3770723) support promoter activation in rodent work.
Treat sequential capture and obligatory joint loading as assumptions
for this route. Borrow competent dimers and coactivators from DBP's
pools. Binding alone does not transfer phosphate or histone marks.

At equal first-site occupancy compare absent and 1 U free CREBBP
with KMT2A and CLOCK present. Loading competes with DBP and allows
REV-ERBα production and heme-dependent ARNTL repression. Count
rev.site, rev.active, tandem, loaded, ROR states and autorepressed
footprints once each toward 0.001 U.
Both new states hold two dimers, only loaded holds one of each cofactor.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l07_nr1d1 as rev, l07_dbp as db, transcription as tx
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class SecondDimer(NucleosomeContact):
    source = "R-HSA-9923010. Assume 1/(U T) association and 2 T residence after first docking."


class Nr1d1Output(Component):
    source = "Replace the single-site approximation, retaining its Pol II weight and export."
    direct: Flow = reads_flow(U / T)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    route = control(target=direct, replace=ac.elongation.turnover * productive * occupied
                    / (actb + aldh2 + 1 * U))


tandem = cell.stock(nucleus, "nr1d1_two_clock_bmal1", U)
loaded = cell.stock(nucleus, "nr1d1_two_clock_bmal1_kmt2a_crebbp", U)
original, = (p for p in rev.parts if isinstance(p, rev.Nr1d1Message))
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=rev.active).named("nr1d1_first_access"),
    SecondDimer(reader=db.clock_bmal1, free=rev.active, bound=tandem),
    RemodelerAccess(pool=tandem).named("nr1d1_tandem_access"),
    db.DbpRecruitment(docked=tandem, mll=db.kmt2a, cbp=db.crebbp, active=loaded).named("nr1d1_load"),
    Nr1d1Output(direct=original.transcribe, productive=ac.productive, actb=tx.actb_available,
                aldh2=tx.aldh2_available, occupied=loaded),
)
start: dict[Stock, Quantity] = {tandem: 0 * U, loaded: 0 * U}
