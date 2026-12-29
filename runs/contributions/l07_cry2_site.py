"""Reserve a tandem CRY2 site inside the existing CRY family budget.

R-HSA-9925650. Mouse inference. Assume two competent CLOCK:BMAL1
dimers per footprint and one KMT2A unit plus one CREBBP, as at PER2.
Apply the same 0.001 U allocation and NAMPT deduction as CRY1.
Use the shared CRY transcript to preserve single translation ownership.
Select the CRY2-dominated l07_cry2 feedback comparison separately from
CRY1-dominated transport. No inferred histone transfer on binding.

At equal dimer and KMT2A vary available CREBBP. Follow loaded CRY2
promoters, PER2 coactivation and shared repressor translation. Count
each footprint once for promoter, twice for dimer and the loaded
state once for each coactivator. Unused promoter share returns to
untracked loci. Rapid feedback follows the common CRY pool.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_dbp as db, transcription as tx
from runs.contributions.l04_bmal1 import cry
from runs.contributions.l07_cry1 import Cry1Message
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_per2 import TandemBinding
from runs.nuclear_inventory import cell, nucleus


site = cell.stock(nucleus, "cry2_promoter", U)
docked = cell.stock(nucleus, "cry2_two_clock_bmal1", U)
active = cell.stock(nucleus, "cry2_two_clock_bmal1_kmt2a_crebbp", U)
start: dict[Stock, Quantity] = {site: 0.001 * U, docked: 0 * U, active: 0 * U}
parts: tuple[Component, ...] = (
    TandemBinding(dimer=db.clock_bmal1, site=site, docked=docked).named("cry2_tandem"),
    RemodelerAccess(pool=docked).named("cry2_docked_access"),
    db.DbpRecruitment(docked=docked, mll=db.kmt2a, cbp=db.crebbp, active=active).named("cry2_load"),
    Cry1Message(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=active, message=cry.message).named("cry2_induced_message"),
)
