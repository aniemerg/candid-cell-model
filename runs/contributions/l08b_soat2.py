"""R-HSA-8876696. SOAT2 esterifies absorbed sterol into particle lipid.

The record names two enzymes, SOAT1 and SOAT2, on one step: ER-membrane
cholesterol plus a cytosolic acyl-CoA giving cholesteryl ester and free
CoA. Only SOAT1 is in the cell, in l01_soat1 with oleoyl-CoA and in the
l05 and l06 files that give it other acyl donors. SOAT2 is the second
enzyme of the pair and it is the one that matters for absorbed sterol,
so it is added here with its own cohort on the same two substrate pools.

Evidence by kind. Measured: PMID 9756920 (Oelkers et al. 1998, JBC)
characterised the two human genes encoding acyl-CoA:cholesterol
acyltransferase-related enzymes, which is the identification of SOAT2
as a distinct human enzyme; PMID 8407899 (Chang et al. 1993) cloned and
functionally expressed the human ACAT1 cDNA in mutant CHO cells, the
basis of the SOAT1 half already here; PMID 19141679 (Chang et al. 2009)
reviews the pair and their tissue distribution, SOAT2 being restricted
largely to intestine and liver while SOAT1 is broad; PMID 26474739 (Zhu
et al. 2015) concerns ACAT1 and plasma-membrane free cholesterol, not
this enzyme. Borrowed: the whole kinetic form. The SterolStorage class
of l01_soat1 is subclassed unchanged, so SOAT2 keeps its effective Hill
exponent of two, its 1 U accessible-sterol midpoint and its 2/(U T)
coefficient, all of which came from purified human ACAT1. No separate
human ACAT2 activation curve, Km or turnover is used: that is an
unknown here, not an assertion that the two enzymes behave alike, and
it is the first thing to replace. Assumed: oleoyl-CoA as the donor, the
same choice l01_soat1 makes, and that the two enzymes do not interact.

What limits the step. The accessible ER cholesterol pool of l02_sc5d.
It is filled by the DHCR7 route there and, in the intestinal scenario,
by NPC1L1 in l01_npc1l1, whose unloading step forms into exactly this
pool; it is drawn by SOAT1, by sulfation and by the sterol transfer
routes. So absorbed luminal cholesterol is what this enzyme competes
for, and with no luminal pulse and no NPC1L1 there is nothing to
esterify. The oleoyl-CoA donor from l06_scd5 is the second limit.
Neither pool had any allocation policy while several components spent
it, so one is added for each at its declaration, in l02_sc5d and
l06_scd5, on the shared proportional 2/T ceiling.

How it affects the next use of its product. This is the part the cell
was missing. l04_apob assembles the nascent apoB48 particle from
translated apoB48 and an intestinal lipid allotment, and l11_apoa4
expands that particle with more of the same allotment before l11_sar1b
dispatches it and l11_cm_retinyl sends a retinyl ester out with it.
That allotment pool had no producer at all: it started empty and
nothing ever filled it, so the whole secretion chain could only run
from a hand-set amount. The cholesteryl ester made here is packaged
into it, one allotment per ester, which gives apoB48 particle assembly
and expansion their first supply and ties them to sterol absorption.
From there the particle reaches the remnant routes of l11_remnant and
l08b_ldlr_remnant_retinyl.

What the packaging step absorbs. Transfer of the ester from the ER
membrane into the growing particle core is one effective 1/T step with
no protein: MTP is assumed permissive, as l04_apob already assumes for
final assembly, and the droplet, the lumenal leaflet and the sorting
between particle core and cytosolic storage are not resolved. One
allotment standing for one cholesteryl ester is a counting convention,
not a composition: a real allotment is mostly triacylglycerol. Replace
it when the particle core is given a composition.

The cohort is conditional. SOAT2 starts empty with no supply, the
convention these files use for a tissue-restricted protein, because
PMID 19141679 puts it in intestine and liver rather than everywhere;
supply it together with a luminal cholesterol pulse and resting NPC1L1
to run the chain. That zero is a scenario choice, not a claim that the
protein is absent.

Compare accessible cholesterol, the SOAT1 ester, the allotment pool and
secreted apoB48 particles at matched oleoyl-CoA as SOAT2 varies,
including zero, and with and without luminal sterol. Count the sterol
once in each of the sterol and oleoyl chain inventories, as l01_soat1
requires, and again in the allotment and the particle. Implemented, not
exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l01_soat1 import SterolStorage
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l04_apob import lipid
from runs.contributions.l06_scd5 import oleoyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntestinalSterolStorage(SterolStorage):
    source = (
        "R-HSA-8876696 and PMID 9756920 for SOAT2 as the second human "
        "enzyme of this step, PMID 19141679 for its intestinal and "
        "hepatic distribution. Every constant is the l01_soat1 one, "
        "measured for purified human ACAT1, not for this enzyme."
    )


class CorePackaging(Component):
    source = (
        "Effective transfer of ER cholesteryl ester into the apoB48 "
        "particle lipid allotment of l04_apob, which otherwise has no "
        "producer. One allotment per ester is a counting convention. "
        "MTP permissive as l04_apob assumes, 1/T unit-input scale, no "
        "protein stock and no droplet or leaflet resolved."
    )
    ester: Stock = reads_amount(U)
    allotment: Stock = reads_amount(U)
    packaging = parameter(1 / T, nonnegative=True)
    package = flow(source=ester, target=allotment, rate=packaging * ester, publish_total=True)


# Declared here with their starting amounts. Both start empty: no
# SOAT2 cohort and no ester in a cell that is not intestinal or hepatic
# in this scenario.
active = cell.stock(cytosol, "er_active_soat2", U)
ester = cell.stock(cytosol, "er_soat2_cholesteryl_oleate", U)
parts: tuple[Component, ...] = (
    IntestinalSterolStorage(enzyme=active, sterol=cholesterol, donor=oleoyl, ester=ester,
                            coa=coa).named("l08b_soat2_esterification"),
    CorePackaging(ester=ester, allotment=lipid).named("l08b_soat2_core_packaging"),
    synthesis(active, 0 * U / T, source="Intestinal or hepatic cohort only, no ongoing supply."),
    degradation(active, 0.05 / T, source="Borrow the l01_soat1 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, ester: 0 * U}
