"""TAp73-induced RFX3 can stabilize a FOXJ1-dependent DNAI1 state.

R-HSA-9960944 and PMID 27257214 support TAp73 activation of RFX3.
Didon et al. (doi:10.1186/1465-9921-14-70), human airway basal
cell reporters and coassociation, support cooperation. Select a
homodimer, assuming one per engaged FOXJ1 footprint. Represent
enhancement by delaying FOXJ1 departure until RFX3 release. Direct
contact and residence kinetics at human DNAI1 remain unresolved.

At fixed initial FOXJ1 compare absent and 0.001 U RFX3 promoter.
TAp73 capture can reduce RFX2 expression. Follow DNAI1 message
and DNAI2 pairing. Count one FOXJ1 and two RFX3 chains in joint.
The same 0.001 U DNAI1 total covers free, FOXJ1-only and joint
states. With no FOXJ1 this branch cannot induce DNAI1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_foxj1 as f, l07_tap73 as p, transcription as tx, translation as tr
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_rfx2 import Rfx2Pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Rfx3Coactivation(NucleosomeContact):
    source = "Didon et al. 2013. Borrow 1/(U T) association and 2 T dwelling from FOXJ1."


dock, = (part for part in f.parts if isinstance(part, f.AirwayDock) and part.free is f.foxj1)
output, = (part for part in f.parts if isinstance(part, f.AirwayOutput) and part.available is dock.bound)
site, bound, chain, dimer, joint = (
    cell.stock(nucleus, name, U) for name in
    ("rfx3_promoter", "rfx3_tap73", "rfx3_chain", "rfx3_homodimer", "dnai1_foxj1_rfx3")
)
message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("rfx3_mrna", "rfx3_inactive_mrna", "rfx3_ribosomes")
)
parts: tuple[Component, ...] = (
    f.AirwayDock(free=p.four, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("rfx3_dock"),
    f.AirwayOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=message).named("rfx3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("rfx3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_rfx3"),
    degradation(chain, 0.1 / T, source="Assume rapid import and 10 T lifetime as for RFX2."),
    Rfx2Pair(chain=chain, pair=dimer).named("rfx3_pair"),
    f.RemodelerAccess(pool=chain).named("rfx3_chain_access"),
    f.RemodelerAccess(pool=dimer).named("rfx3_dimer_access"),
    f.RemodelerAccess(pool=dock.bound).named("dnai1_foxj1_access"),
    Rfx3Coactivation(reader=dimer, free=dock.bound, bound=joint),
    f.AirwayOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=joint, message=output.message).named("rfx3_dnai1_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, chain, dimer, joint, message, inactive, engaged)}
