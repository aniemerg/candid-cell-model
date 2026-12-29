"""Track the jointly activated CYP11A1 transcript fraction in adrenal context.

Q96PN7 IDA 625655, PMID 11349124 and PMID 12101186. Human adrenal
promoter studies support cooperation between TReP-132, SF-1 and CBP/p300.
Choose the shared EP300 pool and model SF-1 occupancy followed by TReP-132
and p300 capture. This ordering is illustrative. Remaining promoter activity
is outside the inducible fraction. No additional acetyltransferase flux.

Supply 0.001 U receptive CYP11A1 sites with or without 1 U nuclear TRERF1.
The available SF-1 pool is also used at CYP19A1. Count all three occupied
states toward SF-1 and both coactivator states toward TRERF1. Only the
final state reserves EP300 from the ongoing AUTS2 and retinoid routes.
"""

from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_mnt, l04_nr0b1 as sf, l07_auts2, transcription as tx
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class AdrenalBinding(sf.SF1Binding):
    source = "PMID 12101186. Use CYP19A1 binding rates as a matched comparison."


class Coactivation(NucleosomeContact):
    source = "PMIDs 11349124 and 12101186. Assume reversible contacts with 2 T residence."


class AdrenalOutput(l04_mnt.MNTTemplate):
    source = "PMID 12101186. Count only the joint promoter-dependent Pol II fraction."


trerf1 = cell.stock(nucleus, "available_trerf1", U)
vacant = cell.stock(nucleus, "cyp11a1_vacant", U)
bound = cell.stock(nucleus, "cyp11a1_sf1", U)
paired = cell.stock(nucleus, "cyp11a1_sf1_trerf1", U)
active = cell.stock(nucleus, "cyp11a1_sf1_trerf1_p300", U)
rna = cell.stock(nucleus, "cyp11a1_induced_rna", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (trerf1, vacant, bound, paired, active, rna)}
binding = AdrenalBinding(free=sf.sf1, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed)
output = AdrenalOutput(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=active, message=rna,
)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=sf.sf1).named("sf1_promoter_access"),
    RemodelerAccess(pool=bound).named("cyp11a1_sf1_access"),
    RemodelerAccess(pool=paired).named("cyp11a1_pair_access"),
    binding, Coactivation(reader=trerf1, free=bound, bound=paired).named("capture_trerf1"),
    Coactivation(reader=l07_auts2.p300, free=paired, bound=active).named("capture_cyp11a1_p300"),
    output,
)
