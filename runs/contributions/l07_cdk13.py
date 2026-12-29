"""A primed CTD cohort on productive Pol II and U2AF recognition.

R03 CPX-359 (1:1 cyclin K and CDK13, ECO:0000353). Recombinant human
kinase assays (Cell Reports, PII S2211124715014382) favor Ser7-primed
CTD repeats. Track only Ser2 labeling of that subset. Assume half the
productive pool carries one eligible repeat. U counts labels, so polymerase
is neither copied nor spent. Each completion clears labels at the actual
recycle rate, assuming unbiased sampling and fast reset after exit.

PMID 21536736 (in vitro CTD-dependent splicing) and PMC3561981 (cellular
Ser2 substitution) motivate enhanced U2AF capture. Assign a pooled signal
to both precursor cohorts because their polymerase histories are unresolved.
No CDK13-specific target or direct change to RNA output is established.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, external, flow, function, parameter, reads_amount,
)
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_u2af as u2, transcription as tx
from runs.nuclear_inventory import cell, nucleus


@function(units_of="primed")
def unlabelled(primed: Quantity, labelled: Quantity) -> Quantity:
    return primed - labelled if primed.value > labelled.value else 0 * U


class CtdPhosphorylation(Component):
    source = (
        "CPX-359. Assume buffered nuclear ATP/ADP and Ser7 supply. At 1 U "
        "kinase, assume labeling competes equally with the 0.5/T exit."
    )
    kinase: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    labelled: Stock = reads_amount(U)
    priming = parameter(0.5, within=(0, 1))
    activity = parameter(0.5 / (U * T), nonnegative=True)
    mark = flow(
        source=external("buffered_ctd_phosphate"), target=labelled,
        rate=activity * kinase * unlabelled.of(priming * productive, labelled),
        publish_total=True,
    )
    clear = flow(
        source=labelled, target=external("ctd_reset_phosphate"),
        rate=ac.elongation.turnover * labelled, publish_total=True,
    )


class AssistedRecognition(Component):
    source = (
        "PMID 21536736. Assume 1 U labelled tails adds one basal recognition "
        "rate. Existing U2AF sharing limits total recognition. PRP19 implicit."
    )
    signal: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    assistance = parameter(1 / (U * U * T), nonnegative=True)
    capture = flow(
        source=free, target=recognized, rate=assistance * signal * precursor * free,
        publish_total=True,
    )


cdk13 = cell.stock(nucleus, "active_cdk13_cyclin_k", U)
labelled = cell.stock(nucleus, "productive_ctd_cdk13_ser2p", U)
start: dict[Stock, Quantity] = {cdk13: 1 * U, labelled: 0 * U}
supply = pt.synthesis(cdk13, 0.1 * U / T, source="Assume assembly replaces initial losses.")
loss = pt.degradation(cdk13, 0.1 / T, source="Synthetic 10 T mean active lifetime.")
kinase = CtdPhosphorylation(kinase=cdk13, productive=ac.productive, labelled=labelled)
actb = AssistedRecognition(
    signal=labelled, precursor=tx.actb.precursor, free=u2.free_u2af, recognized=u2.actb_u2af,
).named("actb_ctd")
aldh2 = AssistedRecognition(
    signal=labelled, precursor=tx.aldh2.precursor, free=u2.free_u2af, recognized=u2.aldh2_u2af,
).named("aldh2_ctd")
parts: tuple[Component, ...] = (supply, loss, kinase, actb, aldh2)
