"""A developing beta-cell INS promoter supplies the shared ER folding route.

Q01101 PMID 18417529 reports insulin promoter occupancy including
human islets and recruitment of cyclin D1 and HDAC3. Rat reporter
inhibition (40-50%) is qualitative context, not a human kinetic fit.
Assume sequential recruitment and silence only the completed complex.
Use the available phospho-HDAC3 corepressor as recruitment competent.
No extra global deacetylation or particular promoter mark inferred.

With permissive INS sites (0.001 U) compare matched INSM1 pulses at
different CDK-free nuclear cyclin D1. Track Sec61 use and PDI oxidation
demand through FKBP2's proinsulin pool. Each promoter holds at most
one of each partner. Each completed translation supplies one chain,
releasing one signal on processing and returning one channel.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr, l05_preprogip as er
from runs.contributions.l02_fkbp2 import trans
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_ccnd1_ar import free
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pp4 import hdac3_p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class InsSite(PromoterBinding):
    source = "PMID 18417529. Borrow GIP accessible capture at 1/(U T) and 2 T residence."


class InsRecruitment(BAF45Binding):
    source = "PMID 18417529. Match INSM1 site kinetics for both partner contacts."


class InsTemplate(Component):
    source = "Use MNT allocation with rapid export. All activators implicit in the permitted site count."
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive * (vacant + first + second) / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


class InsProcessing(er.GipSignalRemoval):
    source = (
        "P01308. Borrow GIP targeting, 1/(U T) docking and SPC 1/T at "
        "saturation. Start in predominant trans state of l02_fkbp2, "
        "allowing exchange before first oxidation. Water implicit."
    )


factor, vacant, first, second, blocked = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "insm1", "ins_promoter", "ins_insm1", "ins_insm1_ccnd1", "ins_insm1_ccnd1_hdac3",
))
message, inactive, busy, cargo, held, signal = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "ins_mrna", "ins_inactive_mrna", "ins_ribosomes", "targeted_preproinsulin",
    "sec61_preproinsulin", "er_ins_signal_peptide",
))
parts: tuple[Component, ...] = (
    InsSite(free=factor, vacant=vacant, bound=first, opened=ac.opened, closed=ac.closed),
    InsRecruitment(scaffold=first, partner=free, assembled=second).named("ins_add_ccnd1"),
    InsRecruitment(scaffold=second, partner=hdac3_p, assembled=blocked).named("ins_add_hdac3"),
    RemodelerAccess(pool=first).named("ins_insm1_access"),
    RemodelerAccess(pool=second).named("ins_ccnd1_access"),
    InsTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                vacant=vacant, first=first, second=second, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("ins_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=cargo).named("translate_ins"),
    InsProcessing(cargo=cargo, channel=er.site, occupied=held, enzyme=er.active, processed=trans, signal=signal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
