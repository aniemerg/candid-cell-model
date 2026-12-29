"""Test TFIIA stabilization of an assembled TFIID promoter contact.

P52655 PMID 30442764 describes human TFIIA-TFIID promoter complexes.
PMID 25996597 distinguishes unprocessed and Taspase1-cleaved TFIIA.
Select only a preprocessed GTF2A1 alpha-beta pair plus GTF2A2 gamma.
Use the existing INHA-associated TFIID as an optional test substrate.
No evidence for INHA-specific selectivity, cleavage dependence or
a direct EDF1-TFIIA interaction is assumed.

At fixed EDF1 and GTF2A2 vary processed GTF2A1. Compare INHA RNA
and downstream ER chain delivery with TAF1 access to CCND1. Stabilize
the bridge by requiring TFIIA release before dissociation, retaining
its original transcription weight. Include held in TFIIA, TFIID,
EDF1, SF-1 and promoter inventories. Track closed factor pulses.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l07_edf1 import bridge, rna
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TfIIaContact(BAF45Binding):
    source = "PMID 30442764. Borrow TAF4-12 unit capture 1/(U T) and 2 T dwell for both steps."


class StabilizedBridge(Component):
    source = "Use the same twofold EDF1 weight only while its original output lacks this site."
    held: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    output = flow(source=external("implicit_nucleotides"), target=transcript,
                  rate=ac.elongation.turnover * productive * 2 * held / (actb + aldh2 + 1 * U),
                  publish_total=True)


pair, gamma, complex_, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "processed_gtf2a1", "free_gtf2a2", "processed_tfiia", "inha_edf1_tfiid_tfiia",
))
parts: tuple[Component, ...] = (
    TfIIaContact(scaffold=pair, partner=gamma, assembled=complex_).named("assemble_tfiia"),
    TfIIaContact(scaffold=bridge, partner=complex_, assembled=held).named("inha_add_tfiia"),
    RemodelerAccess(pool=complex_).named("tfiia_access"),
    RemodelerAccess(pool=bridge).named("inha_edf1_bridge_access"),
    StabilizedBridge(held=held, productive=ac.productive, actb=tx.actb_available,
                     aldh2=tx.aldh2_available, transcript=rna),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
