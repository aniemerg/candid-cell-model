"""Q12772. PMIDs 8156598 and 24478315 motivate sequential
processing and SCAP recycling as in l07_srebp1_release. Track
one N-terminal chain through Golgi cleavage and rapid nuclear
entry. Release one SCAP at site 1 for new loading and leave
residual membrane fragments outside the interval. The existing
TM7SF2 Golgi proxy now reads transient substrate before cleavage.

PMID 17921436 reports PCSK9 SRE binding and promoter activation by
nuclear SREBP2 and SREBP1. Compare a hepatic SREBP2 precursor pulse
with and without INSIG retention at fixed LDLR sites. Allocate
0.001 U additional PCSK9 site weight with HNF1 permissive. Count
two nuclear chains per occupied site. Assume equal contribution per
homodimer and no heterodimer binding. Follow one ER precursor per
translation through autocleavage and COPII delivery to extracellular
LDLR sorting. SREBP1 occupancy draws on its existing LDLR regulator.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_srebp1_release as s, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_pcsk9 import precursor
from runs.contributions.l11_insig1 import golgi2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Pcsk9Output(MNTTemplate):
    source = "PMID 17921436. Borrow LDLR Pol II allocation, rapid export and ER targeting."


membrane = s.golgi_stock("site1_cleaved_srebp2")
active = cell.stock(nucleus, "mature_srebp2", U)
site, one, two = (
    cell.stock(nucleus, key, U) for key in ("pcsk9_sre", "pcsk9_srebp1", "pcsk9_srebp2")
)
message, inactive, engaged = (
    cell.stock(cytosol, "pcsk9_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
parts: tuple[Component, ...] = (
    s.SrebpRelease(first=s.s1p, second=s.s2p, arrived=golgi2, membrane=membrane,
                   active=active, carrier=s.precursor.scap).named("srebp2_release"),
    degradation(active, 0.25 / T, source="Borrow SREBP1 4 T nuclear lifetime for free chains."),
    RemodelerAccess(pool=active).named("mature_srebp2_access"),
    RemodelerAccess(pool=site).named("pcsk9_sre_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("pcsk9_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_pcsk9"),
)
for suffix, factor, occupied in (("one", s.active, one), ("two", active, two)):
    parts += (
        s.LdlrBinding(factor=factor, site=site, bound=occupied).named("pcsk9_contact_" + suffix),
        Pcsk9Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=occupied, message=message).named("pcsk9_output_" + suffix),
    )
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (membrane, active, site, one, two, message, inactive, engaged)
}
