"""Allocate RORA, PGC-1alpha and p300 to CPT1A only in a responsive context.

R-HSA-5663264 infers CPT1A from mouse. PMID 15199055 supports a direct
CPT-1 response in muscle cells. Transfer the promoter logic conditionally
to a CPT1A-expressing cell with l03_bbox1 muscle_fraction=0. The muscle
result alone does not resolve isoform. Assume deacetylated 2P PGC-1alpha
can coactivate before SUMO transfer or RIP140 capture. Binding order is
illustrative. No second acetylation or independent enzyme supply.

Supply 0.001 U sites from residual transcription weight with RORA and
PGC-1alpha. Compare limiting p300 with and without SREBF1 sites. Count
bound, primed and active against RORA, the latter two against PGC-1alpha
and only active against p300. Follow CPT1 ester formation at equal ACC2.
Free plus inhibited CPT1 changes by completed chains less free loss.
Assume rapid outer membrane insertion at translation completion. Leave
the original closed cohort intact without induction or optional loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, transcription as tx, translation as tr
from runs.contributions.l03_bbox1 import cpt1
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebf1 import rora
from runs.contributions.l10_pgc1a import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CptSite(bm.ROREBinding):
    source = "R-HSA-5663264. Borrow accessible RORA exchange and 2 T mean dwell from ARNTL."


class CptPartner(bm.RORCoactivation):
    source = "PMID 15199055. Assume 1/(U T) capture and 0.5/T release for either coactivator."


class CptOutput(bm.ArntlOutput):
    source = "R-HSA-5663264. Assume rapid export and one transcript per productive completion."


vacant = cell.stock(nucleus, "cpt1a_rore", U)
bound = cell.stock(nucleus, "cpt1a_rora", U)
primed = cell.stock(nucleus, "cpt1a_rora_pgc1a_2p", U)
active = cell.stock(nucleus, "cpt1a_rora_pgc1a_2p_p300", U)
message = cell.stock(cytosol, "cpt1a_mrna", U)
inactive = cell.stock(cytosol, "cpt1a_inactive_mrna", U)
engaged = cell.stock(cytosol, "cpt1a_ribosomes", U)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (vacant, bound, primed, active, message, inactive, engaged)
}
loss = degradation(cpt1, 0 / T, source="Closed pulse. For sustained expression borrow ACC2 0.05/T.")
parts: tuple[Component, ...] = (
    CptSite(free=rora, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    CptPartner(available=product, complex_site=bound, recruited=primed).named("cpt1a_pgc1a"),
    CptPartner(available=p300, complex_site=primed, recruited=active).named("cpt1a_p300"),
    RemodelerAccess(pool=product).named("cpt1a_pgc1a_access"),
    RemodelerAccess(pool=bound).named("cpt1a_bound_access"),
    RemodelerAccess(pool=primed).named("cpt1a_primed_access"),
    RemodelerAccess(pool=cpt1).named("cpt1_free_access"),
    CptOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("cpt1a_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cpt1).named("translate_cpt1a"),
    loss,
)
