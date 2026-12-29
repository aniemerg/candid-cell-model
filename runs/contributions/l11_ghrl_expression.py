"""KLF4 at the GHRL promoter supplies preproghrelin for the ER route.

With a vacant GHRL promoter cohort vary free KLF4 or UCN1-occupied
CRHR2 and compare targeted preproghrelin, signal-cleaved proghrelin,
octanoyl transfer and released ghrelin. KLF4 is shared with the CDH1
promoter. Each bound promoter holds one KLF4 and returns it. Occupied
receptor is read, not consumed. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_klf4 import factor as klf4
from runs.contributions.l11_preproghrelin import cargo
from runs.contributions.l11_ucn import occupied as ucn_crhr2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GhrelinPromoter(PromoterBinding):
    source = (
        "R-HSA-422088 O43474. PMID 19327128 KLF4 raises human ghrelin "
        "promoter activity and expression. Assume one KLF4 per promoter "
        "and the open-chromatin gated 1/(U T) encounter and 2 T "
        "residence used for KLF4 at CDH1."
    )


class GhrelinTemplate(Component):
    source = (
        "Assume only KLF4-bound promoters contribute, with the small "
        "Pol II completion share used for other inducible loci. Event "
        "regulators UCN P55089 and CRHR2 Q13324, event references "
        "PMID 15142980, PMID 12050285 and PMID 10604470. Urocortin 1 "
        "lowers ghrelin through CRF2 receptors. Assume the direction "
        "acts on transcription, with a 1 U half level of occupied "
        "receptor and cAMP signalling lumped, magnitude not measured "
        "here. Coexpression of CRHR2 in the ghrelin cell is assumed, "
        "and without occupied receptor the factor is one."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    restraint: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive * available / (actb + aldh2 + 1 * U)
        * half / (half + restraint),
        publish_total=True,
    )


vacant, bound = (cell.stock(nucleus, name, U) for name in ("ghrl_promoter_vacant", "ghrl_promoter_klf4"))
message, inactive, busy = (cell.stock(cytosol, name, U) for name in (
    "ghrl_mrna", "inactive_ghrl_mrna", "ghrl_ribosomes"))
parts: tuple[Component, ...] = (
    GhrelinPromoter(free=klf4, vacant=vacant, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("l11b_klf4_ghrl"),
    GhrelinTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=bound, message=message, restraint=ucn_crhr2).named("l11b_ghrl_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("l11b_ghrl_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=cargo).named("l11b_translate_ghrl"),
)
# Two alleles as a small optional promoter cohort, the scale used for NOS3.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U, busy: 0 * U}
