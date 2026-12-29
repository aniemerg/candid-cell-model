"""Compete PPARA and HNF4A at the angiotensinogen promoter.

R-HSA-1989774. PMID 15067378 (human AGT -1222 to +44 reporter, HepG2
and HeLa cells) found that PPARalpha with RXR activates the promoter
through the same DR1 region that binds HNF-4. Bezafibrate induced it
in HeLa cells, which lack HNF-4, and not in HepG2 cells. Added HNF-4
removed the bezafibrate response. Model one DR1 site as vacant, HNF4A
dimer occupied or PPARA occupied, never both.

Assume equal output per occupied site, since the report gives no
ratio usable here. Competition alone then masks the PPARA response
when HNF4A fills the site. Select free NCOA1 as the PPARA coactivator
and pool MED1, NCOA2, SMARCD3, TBL1X and TBL1XR1 as permissive. HNF4A
output needs no added partner in this limited case.

One message feeds the existing soluble ER route. Each chain takes one
ribosome and SEC61 site, then one mature lipid-linked glycan through
OST-B and one COPII slot. Assume one accessible acceptor per chain as
for other l02_ost clients. P01019 has four annotated N-glycan sites,
so donor use is a lower bound. Stop at secreted prohormone. Renin
cleavage is not represented.

Compare a PPARA pulse at low and high HNF4A dimer. Follow HNF4A left
for F7 and PER2, NCOA1 left for other PPARA targets, mature donor
left for other OST-B clients, and COPII capacity. Implemented without
a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l02_ost as glycan, l06_secretory as entry, l11_copii as coat
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_hnf4a import dimer
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AgtHnf4Contact(NucleosomeContact):
    source = "PMID 15067378. Match the F7 HNF4A encounter at 1/(U T) and 2 T residence."


class AgtOutput(MNTTemplate):
    source = "PMID 15067378. Borrow MNT productive weight and rapid export for either occupied state."


class AgtEntry(entry.LuminalTransit):
    source = (
        "P01019 is a soluble secreted glycoprotein. Pool targeting and "
        "signal removal with initiation as in l06_secretory. Assume 1 T "
        "unit capture and transit and a catalytic template."
    )


class AgtGlycan(glycan.TransferSite):
    source = (
        "RHEA:22980. Borrow the l02_ost low-load transfer at 1/(U² T) on "
        "active OST-B. One acceptor per chain is a lower bound for P01019."
    )


site, by_hnf4, by_ppara, active = nuclear = tuple(cell.stock(nucleus, "agt_" + k, U) for k in (
    "dr1", "hnf4a", "ppara_rxr", "ppara_ncoa1",
))
message, inactive, busy, er, modified, coated, outbound, secreted = cyt = tuple(
    cell.stock(cytosol, k, U) for k in (
        "agt_mrna", "agt_inactive_mrna", "agt_sec61_80s", "agt_er_chain", "agt_er_glycoprotein",
        "agt_copii", "agt_outbound", "secreted_agt",
    )
)
parts: tuple[Component, ...] = (
    AgtHnf4Contact(reader=dimer, free=site, bound=by_hnf4).named("l04_agt_hnf4a_contact"),
    # Match the FABP1 PPRE and coactivator unit encounters of 1 T and 2 T residence.
    CptSite(free=receptor, vacant=site, bound=by_ppara, opened=ac.opened,
            closed=ac.closed).named("l04_agt_ppara_contact"),
    Access(pool=site).named("l04_agt_dr1_access"),
    Access(pool=by_ppara).named("l04_agt_ppara_access"),
    Coactivation(reader=ncoa1, free=by_ppara, bound=active).named("l04_agt_coactivate"),
    *(AgtOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=state, message=message).named(label)
      for state, label in ((by_hnf4, "l04_agt_hnf4a_output"), (active, "l04_agt_ppara_output"))),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_agt_decay"),
    AgtEntry(template=message, channel=entry.site, ribosome=entry.free,
             complex_=busy, lumen=er).named("l04_agt_er_entry"),
    AgtGlycan(ost=glycan.ost, donor=glycan.donor, chain=er, modified=modified,
              carrier=glycan.carrier).named("l04_agt_ost_b"),
    coat.Budding(cargo=modified, capacity=coat.free, loaded=coated, outbound=outbound,
                 arrived=secreted).named("l04_agt_export"),
)
# Assume the DHCR7 template scale of 0.001 U. Every other state starts empty.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
start[site] = 0.001 * U
