"""A conditional EDF1 bridge at the gonadal INHA footprint.

O60869 PMID 10567391 supports human MBF1 binding to TBP and SF-1
and enhanced SF-1-dependent transcription. Apply to INHA as a
hypothesis, without claiming endogenous EDF1 occupancy. Select an
accessible nuclear cohort, treating a TBP contact on intact TFIID
as sufficient. Require unmodified site-bound SF-1. The existing
response continues on sites lacking the complete bridge.

At fixed sites and pro-betaB, vary EDF1. Follow nuclear TFIID
available for CCND1 acetylation, secretory ribosome engagement and
mature inhibin B delivery. One bridge holds one TFIID, one SF-1,
one promoter and one EDF1. Return them before SF-1 release. Count
only the occupied fraction at the enhanced transcription weight.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_taf1 import active
from runs.contributions.l10_nr5a1 import bound, rna
from runs.nuclear_inventory import cell, nucleus


class EdfBridge(Component):
    source = (
        "Borrow 1/T association at unit partners and 2 T residence "
        "from SF-1 binding. Assume twofold completion weight while "
        "bridged within residual Pol II allocation. No kinetic fit."
    )
    occupied: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    machinery: Stock = reads_amount(U)
    bridged: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    output: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    gain = parameter(2, nonnegative=True)
    join = cycle(rate=k * occupied * adapter * machinery,
                 per_cycle=[move(1, occupied, bridged), spend(1, adapter), spend(1, machinery)])
    split = cycle(rate=off * bridged,
                  per_cycle=[move(1, bridged, occupied), form(1, adapter), form(1, machinery)])
    transcribe = flow(source=external("implicit_nucleotides"), target=output,
                      rate=ac.elongation.turnover * productive * gain * (bridged + processed + precursor) / (actb + aldh2 + 1 * U),
                      publish_total=True)


edf = cell.stock(nucleus, "available_edf1", U)
bridge = cell.stock(nucleus, "inha_sf1_edf1_tfiid", U)
processed = cell.stock(nucleus, "inha_edf1_tfiid_tfiia", U)
precursor = cell.stock(nucleus, "inha_edf1_tfiid_uncleaved_tfiia", U)
parts: tuple[Component, ...] = (
    EdfBridge(occupied=bound, adapter=edf, machinery=active, bridged=bridge, processed=processed, precursor=precursor,
              productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available, output=rna),
    RemodelerAccess(pool=bound).named("inha_sf1_access"),
    RemodelerAccess(pool=active).named("active_tfiid_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (edf, bridge, processed, precursor)}
