"""Nuclear DJ-1 competes with ligand-bound AR for PIAS2 isoform 1.

R-HSA-4085331 and PMID 15976810 support K130 SUMO1 transfer by
PIASx alpha. PMID 11477070 motivates competition with AR. Resolve
one exposed site per PARK7 dimer equivalent and one receptor contact
per ligase. Model short occupancy only on the AR branch. Keep the
PIAS1-dependent AR tagging reaction separate. No direct effect on
transcription or inference about binding after SUMO removal.

At fixed ligand-bound AR compare 0 and 0.5 U accessible PARK7.
Follow AR remaining available to RNF6 and PIAS1 and charged donor
remaining for other clients. The marked PARK7 holds one SUMO1
and no longer reserves PIAS2 until editing. Count both occupied
states in the ligase inventory. PIAS2-2 supply remains independent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_suz12 import Suz12Transfer
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_rnf6 import client
from runs.nuclear_inventory import cell, nucleus


class PiasAlphaContact(BAF45Binding):
    source = "PMID 11477070. Borrow equal 1/(U T) encounter and 2 T residence for both clients."


class Park7Transfer(Suz12Transfer):
    source = "PMID 15976810. Borrow PIAS2-2 1/(U T) transfer and 0.5/T effective editing."


pias2a = cell.stock(nucleus, "active_pias2_isoform_1", U)
park7 = cell.stock(nucleus, "nuclear_park7_dimers", U)
held = cell.stock(nucleus, "pias2a_park7", U)
tagged = cell.stock(nucleus, "sumo1_park7_k130", U)
bound = cell.stock(nucleus, "pias2a_androgen_receptor", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pias2a, park7, held, tagged, bound)}
parts: tuple[Component, ...] = (
    PiasAlphaContact(scaffold=pias2a, partner=park7, assembled=held).named("pias2a_dj1"),
    PiasAlphaContact(scaffold=pias2a, partner=client, assembled=bound).named("pias2a_ar"),
    Park7Transfer(client=park7, held=held, tagged=tagged, ligase=pias2a,
                  donor=charged, spent=free, sumo=released),
    RemodelerAccess(pool=pias2a).named("pias2a_access"),
    RemodelerAccess(pool=held).named("held_park7_access"),
    pt.synthesis(pias2a, 0 * U / T, source="Optional nuclear PIAS2-1 pulse."),
    pt.degradation(pias2a, 0.1 / T, source="Borrow free PIAS2-2 10 T lifetime, bound protected."),
)
