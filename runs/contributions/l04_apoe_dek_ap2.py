"""DEK-bound AP-2alpha occupies the APOE promoter and makes secreted apoE.

Reactome R-HSA-8869575 (release 99, nucleoplasm): TFAP2A in complex
with DEK binds the APOE gene promoter. Campillos et al. 2003 (Nucleic
Acids Res 31:1571, PMID 12595566): DEK stimulated AP-2alpha
transactivation of an APOE promoter reporter and gel shifts
suggested stronger AP-2alpha DNA binding. Ji et al. 1994 (J Biol
Chem 269:2764, PMID 8300609), cultured hepatoma cells: secreted
apoE enriches remnant lipoproteins at the cell surface and raises
their binding and uptake, the secretion-capture role. No rate or
fold change is taken from either abstract.

First free apoE. Until now apoE existed only as an assumed
determinant on the incoming remnant of l11_remnant. This file adds
an APOE promoter cohort, its message and a secreted apoE stock. The
promoter is conditional on the DEK-bound AP-2alpha dimer of
l04_dek_tfap2a, which is absent without AP-2alpha supply. Hepatic
APOE output through other factors is not represented: unknown, not
zero.

Model. The DEK:dimer pair binds 0.001 U of APOE promoter at the
doubled encounter used at the TGFA site, and the occupied promoter
takes the l04_mnt Pol II share. The message decays, is translated at
SEC61 and leaves through shared COPII capacity into secreted apoE
(helpers of l04_apoa5_ppara). Outside, apoE pairs reversibly with
apoB48 remnants (l06_apobr). The enriched remnant binds surface
LDLR (l08_ldlr) at twice the plain rate and joins the existing
remnant:LDLR complex of l11_remnant, so coating by LDLRAP1,
uncoating and receptor recycling follow unchanged.

What changes. With AP-2alpha and DEK present, apoE secretion rises
and remnants reach LDLR faster, lowering outside remnants and
surface LDLR and raising endosomal remnant cargo. The pair held on
this promoter is withdrawn from the TGFA site and from DEK and
dimer exchange. The message draws shared ribosomes, SEC61 sites and
COPII slots. One added apoE enters with each enriched remnant and
is counted in the published capture extent, not as a new stock.

Assumed. One pair per promoter, 2 T residence. One added apoE per
remnant, 1/(U T) pairing and 2 T residence outside. The twofold
LDLR binding is a direction from PMID 8300609, not a measured
ratio. HSPG presentation, lipidation of secreted apoE and its
uptake on other particles are not represented. Implemented without
a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_dek_tfap2a as dek, l11_remnant as remnant, transcription as tx
from runs.contributions import translation as tr
from runs.contributions.l04_apoa5_ppara import secretory_route
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_apobr import outside
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l08_ldlr import surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ApoeSite(PromoterBinding):
    source = (
        "R-HSA-8869575; PMID 12595566. One DEK-bound AP-2alpha dimer "
        "per promoter. Open-dependent 2/(U T) encounter, the doubled "
        "value l04_dek_tfap2a assumes, and 2 T residence."
    )


class ApoeOutput(MNTTemplate):
    source = (
        "PMID 12595566, direction only: DEK stimulates AP-2alpha "
        "transactivation of the APOE promoter. Occupied promoters take "
        "the l04_mnt completion share. No basal share is added."
    )


class RemnantEnrichment(NucleosomeContact):
    source = (
        "PMID 8300609: secreted apoE enriches remnants at the cell "
        "surface. Assume one added apoE per remnant, 1/(U T) pairing "
        "and 2 T residence. Not measured here."
    )


class EnrichedCapture(Component):
    source = (
        "PMID 8300609: apoE enrichment raises remnant binding and "
        "uptake. Assume 2/(U T), twice the plain remnant and LDLR "
        "encounter of l11_remnant. The added apoE enters with the "
        "particle. Ratio assumed."
    )
    enriched: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=association * enriched * receptor,
                 per_cycle=[spend(1, enriched), spend(1, receptor), form(1, complex_)],
                 publish_extent=True)


vacant, occupied = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "apoe_promoter", "apoe_promoter_tfap2a_dek",
))
message, inactive, secreted, enriched = cytosolic_states = tuple(
    cell.stock(cytosol, key, U) for key in (
        "apoe_mrna", "apoe_inactive_mrna", "secreted_apoe", "apoe_enriched_apob48_remnant",
    ))
_route, _amounts = secretory_route("apoe", message, secreted)
parts: tuple[Component, ...] = (
    ApoeSite(free=dek.pair, vacant=vacant, bound=occupied, opened=ac.opened, closed=ac.closed,
             association=2 / (U * T)).named("l04_apoe_dek_ap2_binding"),
    ApoeOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l04_apoe_dek_ap2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_apoe_decay"),
    *_route,
    Access(pool=secreted).named("apoe_secreted_access"),
    degradation(secreted, 0.05 / T,
                source="Assume 20 T effective clearance of free extracellular APOE, "
                       "lumping diffusion from the pericellular space."),
    RemnantEnrichment(reader=secreted, free=outside, bound=enriched).named("l04_apoe_remnant_enrichment"),
    EnrichedCapture(enriched=enriched, receptor=surface,
                    complex_=remnant.bound).named("l04_apoe_enriched_remnant_capture"),
    # Separation and LDLR capture both draw the enriched remnant, owned
    # here. The pair, outside remnants and surface LDLR keep their
    # policies in l04_dek_tfap2a, l11_remnant and l08_ldlr.
    Access(pool=enriched).named("l04_apoe_enriched_remnant_access"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, occupied: 0 * U, **{s: 0 * U for s in cytosolic_states}, **_amounts,
}
