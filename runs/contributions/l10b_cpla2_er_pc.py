"""R-HSA-1482856. ER cPLA2alpha takes the arachidonoyl chain back off
the PC that LPCAT3 just made, closing the Lands cycle at the ER.

Reactome places this at the ER membrane: PC [ER membrane] plus water
gives 1-acyl LPC [ER membrane] and a long-chain fatty acid. The listed
catalyst set is PLA2G4A/B/D/F, PLA2G6, PLA2G16 and PLBD1.

Enzyme choice. The queue named PLBD1 Q6P4A8. Leave it out for the same
reason l10_cpla2_pi did on the ER PI branch: the phospholipase B
precursor is a secreted and lysosomal protein (Xu et al. 2009, FEBS J
276:175-86, PMID 19019078, human neutrophils) and this cell already
holds it as lumenal lysosomal LyLAP in l09_abcb9, away from the ER
leaflet. Among the group IV set, Ghomashchi et al. 2010 (J Biol Chem
285:36100-11, PMID 20705608) prepared all six recombinant isoforms and
quantified their phospholipase A1, A2 and lysophospholipase activities
separately: the balance differs strongly between isoforms and human
cPLA2delta in particular carries relatively high phospholipase A1
activity, which would leave 2-acyl LPC rather than the 1-acyl LPC this
event forms. Clark et al. 1991 (Cell 65:1043-51, PMID 1904318) defined
cPLA2alpha as the arachidonate-selective activity with a calcium-
dependent translocation domain. So select PLA2G4A, which the cell
already supplies as one mobile pool (l11_pla2g4a) and already recruits
to the ER membrane under calcium (l10_cpla2_pi). PLA2G16/AdPLA (Duncan
et al. 2008, J Biol Chem 283:25428-36, PMID 18614531) and PLA2G4C
(Yamashita et al. 2009, Biochim Biophys Acta 1791:1011-22, PMID
19501189) are the untaken alternatives; neither adds a distinct stock
here, and l10_pla2g4c_pi already carries the cPLA2gamma branch.

Substrate choice. l01_fads1 builds er_arachidonoyl_pc, the one
acyl-resolved ER PC pool in the cell, when LPCAT3 puts arachidonoyl-CoA
onto 1-acyl LPC. Nothing drained it. Because cPLA2alpha is selective for
sn-2 arachidonate, that pool is the right substrate and needs no assumed
arachidonoyl share, unlike the unspeciated er_pc of l01_pitpna, which is
left to PITPNA export, LRAT in l11_rbp1 and the sn-1 ABHD3 route in
l10_abhd3. Hydrolysis here is therefore the exact reverse of the LPCAT3
step: one glycerophosphocholine backbone moves from arachidonoyl PC back
to the shared 1-acyl LPC pool and one free arachidonate is released.

What limits the step. (1) Calcium, through the ER-recruited share of the
single mobile cPLA2alpha cohort. l11_pla2g4a owns the supply of that
cohort and the proportional policy on it; l11_pla2g4a recruits it to the
Golgi at a 1 U calcium midpoint and l10_cpla2_pi to the ER at 2 U, so
Golgi PC, ER PI and now ER PC all draw on the same enzyme and the
recruited pool is empty until a calcium pulse. Recruitment stays owned by
l10_cpla2_pi; this module only reads the recruited stock as catalyst.
(2) The arachidonoyl PC pool itself, which exists only as fast as LPCAT3
makes it, and so depends on arachidonoyl-CoA, whose one share policy in
l01_fads1 already splits it between LPCAT3 here and MBOAT7 re-acylating
LPI in l10_cpla2_pi.

The next use of the products. The 1-acyl LPC returns to the er_lpc pool
of l12_pnpla6, which PNPLA6 hydrolyzes to glycerophosphocholine, MBOAT2
re-acylates with oleoyl-CoA (l06_scd5) and LPCAT3 re-acylates with
arachidonoyl-CoA, all rationed by the single l06_scd5 share; it can also
migrate to the 2-acyl pool through l01_lpc. The free arachidonate joins
the cytosolic pool ALOX12 oxygenates to 12S-HPETE (l11_alox12) and FATP4
re-activates to arachidonoyl-CoA (l08_fatp4), which is the donor LPCAT3
needs to rebuild the substrate. So the deacylation half of the cycle is
what this adds, and both halves now draw on the same acyl-CoA.

Counts. One backbone per cleavage, conserved from arachidonoyl PC to
1-acyl LPC. One C20 per release, tracked as free acid, then as HPETE or
re-esterified CoA. Water and protons implicit, as in l10_cpla2_pi.

Optional context. Supply arachidonoyl-CoA and mobile cPLA2alpha, raise
cytosolic calcium, and follow arachidonoyl PC, 1-acyl LPC, free
arachidonate, 12S-HPETE and glycerophosphocholine. With LPCAT3 running
and this step off, PC accumulates and the LPC pool drains; with both on,
the chain turns over. Implemented from the equations and parse-checked
only. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_fads1 import pc as er_arachidonoyl_pc
from runs.contributions.l10_cpla2_pi import recruited as er_recruited_pla2g4a
from runs.contributions.l11_alox12 import acid as free_arachidonate
from runs.contributions.l12_pnpla6 import lpc as er_1_acyl_lpc


class ErArachidonoylPcHydrolysis(Component):
    source = (
        "R-HSA-1482856, catalyst PLA2G4A P47712 from the listed set. "
        "Measured, PMID 1904318: cPLA2alpha is selective for sn-2 "
        "arachidonate, so the whole arachidonoyl PC pool is eligible and "
        "no acyl share is assumed, unlike the 0.5 sn-2 arachidonoyl share "
        "l10_cpla2_pi had to assume for unspeciated ER PI. Measured, PMID "
        "20705608: the A1, A2 and lysophospholipase activities of the six "
        "group IV isoforms were quantified separately on vesicles, which "
        "is why alpha and not delta is taken for a 1-acyl product; the "
        "paper gives vesicle specific activities, not a per-enzyme "
        "cellular turnover, so the absolute scale stays assumed. Borrowed: "
        "the 1/(U T) hydrolysis scale l10_cpla2_pi set for the same "
        "recruited cPLA2alpha on ER PI, which is also the scale "
        "l11_pla2g4a uses for the same enzyme on Golgi PC, so the three "
        "substrates differ only by their pools and not by a fitted "
        "preference. Assumed: the ER leaflet presents arachidonoyl PC to "
        "the recruited enzyme without a further access limit, the enzyme "
        "is retained and goes back to the mobile pool through the "
        "l10_cpla2_pi detachment it owns, and water and protons are "
        "buffered. Not modeled: phosphorylation of cPLA2alpha at Ser505, "
        "PIP2 binding at the catalytic domain, acyl migration on the "
        "released LPC, and the lysophospholipase activity the same enzyme "
        "has on its own product."
    )
    recruited: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=activity * recruited * substrate,
        per_cycle=[move(1, substrate, lyso), form(1, acid)],
        publish_extent=True,
    )


# Every stock here is owned elsewhere: the arachidonoyl PC by l01_fads1,
# the ER-recruited enzyme by l10_cpla2_pi with l11_pla2g4a supplying and
# rationing the mobile cohort it comes from, the 1-acyl LPC by
# l12_pnpla6 with the l06_scd5 share, and the free arachidonate by
# l11_alox12 with the l08_fatp4 share. This module declares no stock and
# adds no starting amount, supply or loss of its own. Arachidonoyl PC has
# no share policy because this is still its only consumer; a second one
# would need the owner to add it.
parts: tuple[Component, ...] = (
    ErArachidonoylPcHydrolysis(
        recruited=er_recruited_pla2g4a, substrate=er_arachidonoyl_pc,
        lyso=er_1_acyl_lpc, acid=free_arachidonate,
    ).named("l10b_cpla2_er_arachidonoyl_pc"),
)
start: dict[Stock, Quantity] = {}
