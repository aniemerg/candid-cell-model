"""CHD8-responsive DKK1 supply reaches surface LRP6 after secretion.

R-HSA-9944649 labels DKK2. Thompson et al. PMID 18378692 Fig 5
actually measured DKK1 alongside AXIN2 and NKD2. Follow the measured
paralog only, in the same conditional promoter context. Use the
cytosol-indexed secretory stages of l06_cdh1_copii. Fold ER entry and
processing into translation and assume local extracellular retention.
No assignment of cargo-specific COPII affinity.

Allocate 0.001 U background Pol II weight to DKK1, vary CHD8 at fixed
Wnt and track LRP6 remaining for Axin recruitment. Both occupied forms
retain CTNNB1 and silent retains CHD8. Count loaded cargo in shared
coat capacity and all intracellular, released, receptor-bound and
internalized DKK1 against total translation plus supplied ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_dkk1 import ligand
from runs.contributions.l04_dkk1_oct4 import vacant, message, inactive
from runs.contributions.l04_apoa5_ppara import SolubleEntry
from runs.contributions import l06_secretory as entry
from runs.contributions.l07_chd8 import BetaTemplate, Chd8Contact, Nkd2Output, beta, chd8
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Dkk1Output(Nkd2Output):
    source = "PMID 18378692. Borrow NKD2 per-site output and rapid export."


class Dkk1Release(Component):
    source = "Assume conventional secretion with a 2 T post-Golgi delay as in pooled dispatch."
    golgi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    secrete = flow(source=golgi, target=outside, rate=release * golgi, publish_total=True)


responding, silent = (
    cell.stock(nucleus, f"dkk1_{state}", U) for state in ("ctnnb1", "ctnnb1_chd8")
)
engaged, er, loaded, outbound, golgi = (
    cell.stock(cytosol, f"dkk1_{state}", U)
    for state in ("sec61_80s", "er", "copii", "outbound", "golgi")
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (responding, silent, engaged, er, loaded, outbound, golgi)
}
parts: tuple[Component, ...] = (
    BetaTemplate(free=beta, vacant=vacant, bound=responding, opened=ac.opened,
                 closed=ac.closed).named("dkk1_beta"),
    # OCT4/SOX2 and CTNNB1 compete for the same vacant element.
    RemodelerAccess(pool=vacant).named("dkk1_vacant_access"),
    Chd8Contact(reader=chd8, free=responding, bound=silent).named("dkk1_chd8"),
    RemodelerAccess(pool=responding).named("dkk1_response_access"),
    Dkk1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=responding, message=message).named("dkk1_chd8_output"),
    # The shared message decays in l04_dkk1_oct4. Both promoter routes
    # feed this one secretory chain and the same extracellular ligand.
    SolubleEntry(template=message, channel=entry.site, ribosome=entry.free,
                 complex_=engaged, lumen=er).named("translate_dkk1"),
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("dkk1_export"),
    Dkk1Release(golgi=golgi, outside=ligand),
)
