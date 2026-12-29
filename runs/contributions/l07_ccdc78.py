"""R-HSA-9962098. MCIDAS output supplies the same organizer DEUP1 uses.

Human respiratory cells (doi:10.1038/ncomms5418) support
dependence of CCDC78 protein on MCIDAS. Treat E2F4 and E2F5 assemblies
as alternative effective inputs as for DEUP1. Direct DNA binding and
equal potency at CCDC78 are assumptions. Promoter weight is available
only in the multiciliated context.

At fixed growth material compare depleted and replete organizer. Each
occupied template ties up one complex away from DEUP1. New organizer
can increase CEP152 recruitment only where DEUP1 sites exist. Count
CCDC78 across free, localized and growing states. Basal 0.5 U is a
pre-existing reserve, not another translation source.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l12_mcidas as edm4, l07_edm5 as edm5, transcription as tx, translation as tr
from runs.contributions.l02_ccdc78 import ccdc78
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


site = cell.stock(nucleus, "ccdc78_promoter", U)
message = cell.stock(cytosol, "ccdc78_mrna", U)
inactive = cell.stock(cytosol, "inactive_ccdc78_mrna", U)
engaged = cell.stock(cytosol, "ccdc78_ribosomes", U)
start: dict[Stock, Quantity] = {site: 0.001 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=site).named("ccdc78_site_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("ccdc78_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=ccdc78).named("translate_ccdc78"),
    RemodelerAccess(pool=ccdc78).named("ccdc78_free_access"),
    degradation(ccdc78, 0.05 / T, source="Assume 20 T free lifetime, long relative to growth."),
)
for label, factor in (("ccdc78_edm4", edm4.assembled), ("ccdc78_edm5", edm5.assembled)):
    occupied = cell.stock(nucleus, label, U)
    start[occupied] = 0 * U
    parts += (
        edm4.DeupBinding(free=factor, vacant=site, bound=occupied, opened=ac.opened,
                         closed=ac.closed).named(label + "_bind"),
        edm4.DeupOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=occupied, message=message).named(label + "_output"),
    )
