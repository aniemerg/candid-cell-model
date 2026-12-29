"""Sp1 joins activated SMAD complexes for a stronger hold on CDKN2B.

R-HSA-2187309, with R-HSA-9736979 and R-HSA-2187303 for the
promoter. PMID 11013220 (epithelial cells) describes a
TGF-beta-induced complex of Smad2, Smad3, Smad4 and Sp1 at
p15Ink4B. Smad2 and Smad4 each bind Sp1 directly. Smad3 reaches it
through them and binds the promoter itself. Mutating either the Sp1
or the Smad sequences reduced or abolished the response. No
affinity, rate or fold change is given.

The CDKN2B site of l07_znf217_p15 already takes the SMAD2:SMAD4
pair with Sp1 left implicit. That older route is kept as it is. It
likely overstates induction without Sp1, since the paper found the
Sp1 sites needed. Add an explicit Sp1 partner for the pair and for
the 2:1 SMAD3:SMAD4 trimer, each of which holds a direct Sp1
contact. Assume one Sp1 per complex, 1/(U T) contact and 2 T
residence. The joint complex binds the site with twice the
association of the plain pair, an assumed and replaceable measure
of cooperation, and feeds the same CDKN2B message.

Available Sp1 is an optional supplied pool and is the limiting
partner. It is shared with the CDH1 and PDGFA promoters and the
sterol-responsive FASN, GGPS1, IDI1, MVK and PMVK templates.
Compare a TGFBR1 pulse with and without Sp1. Follow p15 and CDK4
left for cyclin D1, SMAD complexes left for SERPINE1, FOXO3 and
menin, and the site shared with ZNF217. Each complex keeps one Sp1
and its SMAD chains with their phosphates, on or off the template.
Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_znf217_p15 as locus, transcription as tx
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l07_lrrfip1 import sp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rbpms import ReporterBinding, ReporterOutput, imported
from runs.contributions.l07_smad7_pai import trimer
from runs.nuclear_inventory import cell, nucleus


class Sp1Contact(SkaPairing):
    source = "PMID 11013220 for the Smad2 and Smad4 contacts. Assume 1/(U T) encounter and 2 T residence."


class CooperativeSite(ReporterBinding):
    source = "Assume twice the plain SMAD association with AFP-like chromatin gating and 2 T residence."


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
joint: dict[str, Stock] = {}  # Sp1-bound SMAD complexes by label, for other promoters.
for label, smad in (("smad2_smad4", imported), ("smad3_smad4", trimer)):
    complex_ = cell.stock(nucleus, "sp1_" + label, U)
    occupied = cell.stock(nucleus, "cdkn2b_sp1_" + label, U)
    start.update({complex_: 0 * U, occupied: 0 * U})
    joint[label] = complex_
    parts += (
        Sp1Contact(first=smad, second=sp1, pair=complex_).named("l07_sp1_" + label + "_contact"),
        RemodelerAccess(pool=complex_).named("l07_sp1_" + label + "_access"),
        CooperativeSite(free=complex_, vacant=locus.vacant, bound=occupied, opened=ac.opened,
                        closed=ac.closed, association=2 / (U * T)).named("l07_cdkn2b_sp1_" + label),
        ReporterOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                       available=occupied, message=locus.message).named("l07_cdkn2b_sp1_" + label + "_output"),
    )
