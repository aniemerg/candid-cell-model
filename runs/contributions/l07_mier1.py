"""Q8N108. PMID 15117948 reports human MIER1 binding to Sp1,
interference with GC box recognition and HDAC-independent repression
of its own promoter. Model a soluble Sp1 complex inaccessible to all
modeled DNA contacts. This deliberately tests sequestration alone
without assigning HDAC1 action or simultaneous DNA occupancy.

At fixed Sp1 compare absent and 0.001 U competent MIER1 locus.
Monitor MIER1 RNA and Sp1 remaining for PDGFA. Feedback can
attenuate activation after an initial round of translation. Count
one Sp1 per occupied site or masked complex. Each completed chain
joins the free or masked inventory until free-factor turnover.
Assume rapid nuclear entry and lump promoter GC boxes together.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_lrrfip1 import sp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MierSite(PromoterBinding):
    source = "Borrow PDGFA open-dependent 1/(U T) Sp1 association and 2 T residence."


class MierMask(NucleosomeContact):
    source = "Assume soluble 1:1 interaction with matching 1/(U T) encounter and 2 T residence."


class MierOutput(MNTTemplate):
    source = "Assume one rapidly exported MIER1 RNA per Sp1-dependent completion."


factor, vacant, bound, masked = (
    cell.stock(nucleus, key, U) for key in
    ("nuclear_mier1", "mier1_gc_site", "mier1_promoter_sp1", "mier1_masked_sp1")
)
message, inactive, engaged = (
    cell.stock(cytosol, "mier1_" + key, U) for key in ("mrna", "inactive", "ribosomes")
)
parts: tuple[Component, ...] = (
    MierSite(free=sp1, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    MierOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("mier1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=factor).named("translate_mier1"),
    MierMask(reader=factor, free=sp1, bound=masked),
    RemodelerAccess(pool=factor).named("mier1_access"),
    pt.degradation(factor, 0.1 / T, source="Borrow MNT 10 T free lifetime, protection while bound."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, vacant, bound, masked, message, inactive, engaged)}
