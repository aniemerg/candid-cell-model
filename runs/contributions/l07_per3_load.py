"""R-HSA-9909400. Load three CLOCK dimers on the same PER3 promoter.

PMID 28821614 mouse reporter assays support cooperative E box-like
elements and residual cycling when all three are impaired. Approximate
the latter by retaining 20% of the original effective clock response
(indirect inputs unresolved). Allocate 80% to fully occupied promoters.
These weights, order of capture, and 0.001 U promoter scale are assumed.
Borrow DBP's competent phosphodimer, KMT2A and CREBBP with no second
charge for phosphorylation or catalytic flux for association alone.

One footprint progresses through zero, one, two and three dimers.
Loading retains three dimers and one coactivator each. Compare 0 and
0.5 U CREBBP at fixed initial CLOCK and KMT2A. Loading limits DBP
coactivation and increases PER3-mediated PER1/2 nuclear entry. Use
only PER3's third of the PER budget after the NAMPT split.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l07_dbp as db, l07_per3 as p, transcription as tx
from runs.contributions.l07_nr1d1_load import SecondDimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Per3Allocation(Component):
    source = "Assume full loading reaches 80% of PER3 capacity before existing CRY feedback."
    direct: Flow = reads_flow(U / T)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    cry: Stock = reads_amount(U)
    per: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    allocate = control(
        target=direct,
        replace=0.2 * direct.baseline + 0.8 * (1 - p.allocation.fraction) * ac.elongation.turnover
        * productive * (0.125 * U / 3) / (actb + aldh2 + 1 * U)
        * occupied / (0.001 * U) / (1 + (cry / (0.01 * U)) * (1 + per / (0.01 * U))),
    )


site = cell.stock(nucleus, "per3_promoter", U)
single = cell.stock(nucleus, "per3_one_clock_bmal1", U)
double = cell.stock(nucleus, "per3_two_clock_bmal1", U)
triple = cell.stock(nucleus, "per3_three_clock_bmal1", U)
loaded = cell.stock(nucleus, "per3_three_clock_bmal1_kmt2a_crebbp", U)
original, = (component for component in p.parts if isinstance(component, p.Per3Output))
parts: tuple[Component, ...] = (
    db.DbpDock(free=db.clock_bmal1, vacant=site, bound=single,
               opened=ac.opened, closed=ac.closed).named("per3_first"),
    SecondDimer(reader=db.clock_bmal1, free=single, bound=double).named("per3_second"),
    SecondDimer(reader=db.clock_bmal1, free=double, bound=triple).named("per3_third"),
    RemodelerAccess(pool=single).named("per3_single_access"),
    RemodelerAccess(pool=double).named("per3_double_access"),
    RemodelerAccess(pool=triple).named("per3_triple_access"),
    db.DbpRecruitment(docked=triple, mll=db.kmt2a, cbp=db.crebbp, active=loaded).named("per3_load"),
    Per3Allocation(direct=original.transcribe, productive=ac.productive, actb=tx.actb_available,
                   aldh2=tx.aldh2_available, cry=p.clock.cry, per=p.clock.per, occupied=loaded),
)
start: dict[Stock, Quantity] = {site: 0.001 * U, single: 0 * U, double: 0 * U, triple: 0 * U, loaded: 0 * U}
