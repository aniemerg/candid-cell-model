"""Route a phosphorylated CLOCK:BMAL1 fraction to DBP transcription.

R-HSA-9929319 (mouse inference) identifies one promoter E-box and
two intronic sites. Resolve only promoter occupancy, assuming permissive
intronic context and one KMT2A set plus one CREBBP per active promoter.
Like l07_clockac, select already competent dimers (BMAL1 S90, CLOCK
T451/T461) without charging them again. Assume return on departure.
Proteolysis-dependent promoter cycling remains unresolved.

Occupancy removes dimers from PER/CRY and holds both coactivators
away from bulk H3K4 and K18 writing. Commit up to 0.001 U background
Pol II weight. Follow one rapid export per completion to ribosome demand.
No histone modification is counted merely for recruiting the enzymes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.acetylation import crebbp
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_clock import clock_bmal1
from runs.contributions.l07_kmt2a import kmt2a
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class DbpDock(PromoterBinding):
    source = "R-HSA-9929319. Assume AFP promoter accessibility and 2 T residence."


class DbpRecruitment(Component):
    source = "Assume concerted coactivation in 1 T at unit partners and 2 T residence."
    docked: Stock = reads_amount(U)
    mll: Stock = reads_amount(U)
    cbp: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=k * docked * mll * cbp,
                 per_cycle=[spend(1, docked), spend(1, mll), spend(1, cbp), form(1, active)])
    release = cycle(rate=off * active,
                    per_cycle=[spend(1, active), form(1, docked), form(1, mll), form(1, cbp)])


class DbpOutput(MNTTemplate):
    source = "R-HSA-9929319. Assume one transcript weight per coactivated DBP promoter."


site = cell.stock(nucleus, "dbp_promoter", U)
docked = cell.stock(nucleus, "dbp_clock_bmal1", U)
active = cell.stock(nucleus, "dbp_clock_bmal1_kmt2a_crebbp", U)
message = cell.stock(cytosol, "dbp_mrna", U)
inactive = cell.stock(cytosol, "inactive_dbp_mrna", U)
engaged = cell.stock(cytosol, "dbp_ribosomes", U)
dbp = cell.stock(nucleus, "dbp_transcription_factor", U)
parts: tuple[Component, ...] = (
    DbpDock(free=clock_bmal1, vacant=site, bound=docked, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=docked).named("dbp_clock_access"),
    DbpRecruitment(docked=docked, mll=kmt2a, cbp=crebbp, active=active),
    DbpOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("dbp_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=dbp).named("translate_dbp"),
    degradation(dbp, 0.25 / T, source="Rapid nuclear arrival. Borrow clock family 4 T lifetime."),
)
start: dict[Stock, Quantity] = {site: 0.001 * U, docked: 0 * U, active: 0 * U,
                               message: 0 * U, inactive: 0 * U, engaged: 0 * U, dbp: 0 * U}
