"""Let PPARA-induced TRIB3 hold resting AKT2 before activation.

R-HSA-1989767. PMID 15107844 (mouse liver and hepatocytes) reports
that PGC-1 promotes hepatic insulin resistance through
PPARalpha-dependent induction of TRB-3. PMID 20110263 (HepG2
PPARalpha ChIP-chip with GW7647) is the event reference. Borrow
direction from the mouse report, with no fold change. Select free
NCOA1 as the one coactivator and pool the other listed cofactors,
and PGC-1 itself, as permissive.

PMID 12791994: TRB3 binds Akt and inhibits its activation by insulin
in liver. Assume one TRIB3 per unmarked AKT2 and that the held kinase
receives neither the mTORC2 nor the PDPK1 mark until release. AKT1
and other TRIB3 partners are not represented.

Held kinase leaves the resting pool that l11_ins_akt2 activates, so
active AKT2 and its marks on AS160, C2CD5, FOXO4, PDE3B and RalGAP
fall during an insulin pulse. Compare insulin with and without a
prior PPARA pulse at fixed resting AKT2 and PIP3. Count one AKT2 and
one TRIB3 per held unit. Held units do not retire here, so a
sustained comparison needs a loss for them. Implemented without a
run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ins_akt2 import resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class KinaseHold(NucleosomeContact):
    source = (
        "PMID 12791994. Assume 1/(U T) capture and 2 T residence, for "
        "lack of a measured affinity usable in U."
    )


trib3, held, engaged = states = tuple(cell.stock(cytosol, k, U) for k in (
    "cytosolic_trib3", "trib3_resting_akt2", "trib3_ribosomes",
))
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("trib3", ncoa1)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=trib3).named("l04_translate_trib3"),
    # Translation is the only source. The free lifetime is assumed.
    degradation(trib3, 0.1 / T, source="Assume 10 T lifetime, matching resting AKT2."),
    Access(pool=trib3).named("l04_trib3_access"),
    KinaseHold(reader=trib3, free=resting, bound=held).named("l04_trib3_akt2_hold"),
)
start.update({s: 0 * U for s in states})
