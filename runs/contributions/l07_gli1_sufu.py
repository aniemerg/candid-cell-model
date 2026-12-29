"""P08151. PMID 10559945 supports human SUFU binding and cytoplasmic
retention of GLI1. Select that route in a developmental context,
excluding additional nuclear SUFU action. S1568786418303343
(Regulation of GLI1 by cis DNA elements and epigenetic marks)
supports GLI1-dependent intronic reporter activity. Pool six human
binding sites into one productive footprint with cofactors permissive.
Assume the resulting feedback operates only with a supplied locus
(0.001 U residual Pol II weight) and competent initial GLI1.

Compare SUFU pulses at fixed initial GLI1. Capture can reduce both
nuclear entry and access to AMPK, changing subsequent beta-TrCP
demand. Add retained, nuclear and DNA-bound to the six l12_gli1
states including peptide equivalents. Their sum increases by one
per translation. Count one SUFU per retained molecule. No direct
ligand input or second GLI1 disposal route.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_gli1 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GliShuttle(Component):
    source = "Assume 1 T bidirectional transit for unbound GLI1 with transport factors buffered."
    available: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=available, target=nuclear, rate=transit * available)
    leave = flow(source=nuclear, target=available, rate=transit * nuclear)


class GliBinding(NucleosomeContact):
    source = "Assume 1/(U T) capture and 2 T residence for SUFU and intron as for MYC-MAX occupancy."


class GliOutput(MNTTemplate):
    source = "Borrow NCL intronic response scale, including rapid RNA processing and export."


sufu, retained, message, inactive, engaged = (
    cell.stock(cytosol, key, U) for key in
    ("available_sufu", "sufu_gli1", "gli1_mrna", "inactive_gli1_mrna", "gli1_ribosomes")
)
nuclear, vacant, bound = (
    cell.stock(nucleus, key, U) for key in ("active_gli1", "gli1_intron_available", "gli1_intron_bound")
)
parts: tuple[Component, ...] = (
    GliBinding(reader=sufu, free=client, bound=retained).named("sufu_retention"),
    GliShuttle(available=client, nuclear=nuclear),
    RemodelerAccess(pool=nuclear).named("nuclear_gli1_access"),
    # l09_gli1_pka marks SUFU-held GLI1 beside its release. One policy, published here.
    RemodelerAccess(pool=retained).named("sufu_gli1_access"),
    GliBinding(reader=nuclear, free=vacant, bound=bound).named("gli1_intron_contact"),
    GliOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("gli1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=client).named("translate_gli1"),
)
# Conserved SUFU pulse over the short shuttling comparison.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (sufu, retained, message, inactive, engaged, nuclear, vacant, bound)
}
