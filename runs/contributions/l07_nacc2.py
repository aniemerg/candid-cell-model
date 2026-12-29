"""Recruit NuRD through NACC2 at a finite MDM2 promoter cohort.

Q96BF6 PMID 22926524 supports promoter binding, NuRD recruitment
and MDM2 repression in human cell studies. Select an available
CHD4-MBD3-GATAD2A assembly. Assume the joint footprint alone
silences, so NACC2 occupancy without NuRD retains basal output.
Keep the same pooled K27 activity as in l07_tcf19, without
inferring a particular histone mark at MDM2.

At fixed 0.001 U available sites compare NACC2 pulses. Track NuRD
left for other loci, incoming MDM2 and pore SUMO1 donor allocation.
Count one site and factor per occupied footprint and one NuRD in
the silent state. Assume rapid RNA export and pore targeting of
new chains. Preserve existing ARF competition and downstream loss.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_tcf19 as n, transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_ranbp2_mdm2 import incoming
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NaccContact(BAF45Binding):
    source = "Borrow TCF19 1/(U T) recruitment and 2 T dwell."


class MdmTemplate(Component):
    source = "Borrow MNT background Pol II weight, shared between free and primed states."
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transcribe = flow(source=external("implicit_nucleotides"), target=message,
                      rate=ac.elongation.turnover * productive * (vacant + primed) / (actb + aldh2 + 1 * U),
                      publish_total=True)


factor, vacant, primed, silent = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "free_nacc2", "mdm2_promoter", "mdm2_nacc2", "mdm2_nacc2_nurd",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "mdm2_mrna", "mdm2_inactive", "mdm2_ribosomes",
))
parts: tuple[Component, ...] = (
    PromoterBinding(free=factor, vacant=vacant, bound=primed,
                    opened=ac.opened, closed=ac.closed).named("mdm2_nacc2_contact"),
    NaccContact(scaffold=primed, partner=n.assembled, assembled=silent),
    RemodelerAccess(pool=primed).named("mdm2_nacc2_access"),
    n.Deacetylation(catalyst=silent, substrate=n.acetylated, recovered=n.unmarked).named("mdm2_nurd_erase"),
    MdmTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                vacant=vacant, primed=primed, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("mdm2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=incoming).named("translate_mdm2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
