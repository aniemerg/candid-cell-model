"""Resolve coactivator availability for the optional hepatic RORC route.

R-HSA-9925862, inferred from mouse, assigns one KMT2A and one CREBBP
per promoter with one competent CLOCK:BMAL1. PMC3458568 supports
CLOCK activation and CRY inhibition in Huh-7 reporters. Assume CRY
and joint coactivation exclude one another on the same bound dimer.
No new modification or dimer supply. Borrow DBP's concerted capture
(1/(U² T)) and 2 T dwell. Count loaded once in the RORC locus total
along with site, active and blocked, and once for each held partner.

At 0.001 U hepatic site weight compare absent and 1 U available KMT2A
with equal CREBBP. Loading competes with CRY capture and DBP loading.
Only loaded promoters generate RORγ1 message for ARNTL competition.
Preserve the zero-site default outside this context.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_rorc as r, l07_dbp as db, transcription as tx
from runs.contributions.l07_nr1d1_load import Nr1d1Output
from runs.nuclear_inventory import cell, nucleus


class RorcCompletion(Nr1d1Output):
    source = "R-HSA-9925862. Retain the existing completion weight only for loaded RORC."


loaded = cell.stock(nucleus, "rorc_clock_bmal1_kmt2a_crebbp", U)
original, = (component for component in r.parts if isinstance(component, r.PeripheralOutput))
parts: tuple[Component, ...] = (
    db.DbpRecruitment(docked=r.active, mll=db.kmt2a, cbp=db.crebbp, active=loaded).named("rorc_load"),
    RorcCompletion(direct=original.transcribe, productive=ac.productive, actb=tx.actb_available,
                   aldh2=tx.aldh2_available, occupied=loaded),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}
