"""R-HSA-5663293 infers positive RORA action on SREBF1 from mouse.

Supply 0.001 U responsive promoter and 1 U RORA. Resolve RORA exchange
with l07_arntl's unbound sets, leaving PGC-1α and NRIP1 available
for reassociation. SREBF1 requires only RORA and p300 here.

Assume rapid export and ER insertion on the l11_insig1 interface.
Compare 0 or 0.1 U extra free SCAP. Count one per cargo as in CPX-25749
accounting across reserve, mobile, both retained and transport states.
Only paired chains join INSIG retention and COPII export. No cleavage
or recycling in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, l07_auts2, l11_insig1, transcription as tx, translation as tr
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ReceptorExchange(BAF45Binding):
    source = "R-HSA-9911560. Assume reversible allocation to matched sets at 1/(U T) and 0.5/T."


class SterolSite(bm.ROREBinding):
    source = "R-HSA-5663293. Assume the same open fraction and RORA residence as at ARNTL."


class SterolActivation(bm.RORCoactivation):
    source = "R-HSA-5663293. Match p300 exchange at ARNTL."


class SterolTranscript(bm.ArntlOutput):
    source = "R-HSA-5663293. One induced transcript per productive completion."


class ScapLoading(Component):
    source = "CPX-25749. Assume stable cargo capture on a 1 T scale at 1 U SCAP."
    chain: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * chain * carrier,
                 per_cycle=[spend(1, chain), spend(1, carrier), form(1, paired)], publish_extent=True)


rora = cell.stock(nucleus, "free_rora", U)
cofactors = cell.stock(nucleus, "ppargc1a_nrip1_sets", U)
vacant = cell.stock(nucleus, "srebf1_rore", U)
bound = cell.stock(nucleus, "srebf1_rora", U)
active = cell.stock(nucleus, "srebf1_rora_p300", U)
message = cell.stock(cytosol, "srebf1_mrna", U)
inactive = cell.stock(cytosol, "srebf1_inactive_mrna", U)
engaged = cell.stock(cytosol, "srebf1_ribosomes", U)
chain = cell.stock(cytosol, "er_srebf1_precursor", U)
scap = cell.stock(cytosol, "er_free_scap", U)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (rora, cofactors, vacant, bound, active, message, inactive, engaged, chain, scap)
}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=bm.partners).named("arntl_sets_access"),
    RemodelerAccess(pool=rora).named("rora_access"),
    # RORA exchange here and the SREBF1 LXRE cofactor of l04_srebf1_lxr
    # both draw the PGC-1alpha:NRIP1 sets, so their one policy sits here.
    RemodelerAccess(pool=cofactors).named("ppargc1a_nrip1_sets_access"),
    ReceptorExchange(scaffold=rora, partner=cofactors, assembled=bm.partners),
    SterolSite(free=rora, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=bound).named("srebf1_rora_access"),
    SterolActivation(available=l07_auts2.p300, complex_site=bound, recruited=active),
    SterolTranscript(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("srebf1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_srebf1"),
    ScapLoading(chain=chain, carrier=scap, paired=l11_insig1.er1),
)
