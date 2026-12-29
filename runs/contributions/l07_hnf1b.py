"""HNF1B links renal PCBD2 partitioning to Kir5.1 supply.

P35680 PMID 28577853 reports a conserved Kcnj16 promoter contact
and activation in renal models. doi:10.1096/fj.202002022R Fig 4B
reports 42% lower HNF1B-mediated KCNJ16 reporter activation with
PCBD2 in HEK293 cells. Use this as a relative weight at full binding
only. Do not infer a renal channel fold change. Use a 2:2 complex
as in l06_pcbd2 with rapid cofactor exchange across the nuclear pore.

With fixed HNF1B dimers, 0.001 U sites and available Kir4.1 compare
two PCBD2 dimer pulses. Check pterin turnover, 2:2 channel formation
and potassium exchange at equal proton levels. Count one dimer each
of HNF1B and PCBD2 in the attenuated state, two Kir5.1 per mixed
channel. Exclude proximal Kir4.2 for the distal scenario.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_pcbd2 import dimer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_kir41 import five
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class HnfSite(PromoterBinding):
    source = "Borrow 1/(U T) accessible contact and 2 T dwell for a competent HNF1B dimer."


class PcbdContact(BAF45Binding):
    source = "Assume PCBD2 binds after promoter capture at the same encounter and release rates."


class KirTemplate(Component):
    source = "Borrow MNT allocation and rapid export. Model only the HNF1B-dependent component."
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    weight = parameter(0.58, within=(0, 1))
    transcribe = flow(source=external("implicit_nucleotides"), target=message,
                      rate=ac.elongation.turnover * productive * (full + weight * partial)
                      / (actb + aldh2 + 1 * U), publish_total=True)


class KirDelivery(Component):
    source = (
        "Assume successful membrane insertion and maturation over 2 T "
        "as in VEGFR2 delivery. Stop at assembly-competent chains, "
        "leaving channel assembly and surface placement to l08_kir41."
    )
    nascent: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    rate = parameter(0.5 / T, nonnegative=True)
    mature = flow(source=nascent, target=available, rate=rate * nascent)


hnf, site, bound, held = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "hnf1b_dimer", "kcnj16_site", "kcnj16_hnf1b", "kcnj16_hnf1b_pcbd2",
))
message, inactive, busy, chain = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "kcnj16_mrna", "kcnj16_inactive", "kcnj16_ribosomes", "nascent_kcnj16",
))
parts: tuple[Component, ...] = (
    HnfSite(free=hnf, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    PcbdContact(scaffold=bound, partner=dimer, assembled=held),
    RemodelerAccess(pool=bound).named("kcnj16_hnf1b_access"),
    KirTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                full=bound, partial=held, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("kcnj16_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_kcnj16"),
    KirDelivery(nascent=chain, available=five).named("hnf1b_kirdelivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
