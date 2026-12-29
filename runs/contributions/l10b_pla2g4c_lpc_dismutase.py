"""R-HSA-1482816, deepened. The ER cPLA2gamma of this catalyst set runs
a CoA-independent LPC dismutase, rebuilding PC from two LPC without an
acyl-CoA and sending the spare head group to choline recovery.

The queued event is PC [ER membrane] plus water giving 1-acyl LPC [ER
membrane] and a long-chain fatty acid, with the catalyst set PLA2G2A,
PLA2G4C or PNPLA8. That hydrolysis is already in this cell at the ER:
l10b_cpla2_er_pc runs it with calcium-recruited cPLA2alpha on the
arachidonoyl PC pool, and l10_pla2g4c_pi already runs the matching
resting PI event (R-HSA-1482868) with PLA2G4C itself. Repeating the same
PC-to-LPC chemistry with a second enzyme on the same pools would add a
parallel copy, not a mechanism, so take the distinct supported step of
the same listed catalyst instead. PLA2G2A is secreted and belongs to the
surface branch l10b_spla2_pc; PNPLA8 is absent from this cell and would
need its own supply.

The step. Yamashita et al. 2009 (Biochim Biophys Acta 1791:1011-22,
PMID 19501189) purified recombinant human cPLA2gamma and found it
catalyzes an acyltransferase reaction from one molecule of LPC to
another, forming PC: the lysophospholipid dismutase reaction. LPC and
LPE acted as both donor and acceptor; lysophosphatidylserine,
lysophosphatidylinositol and LPA did not, and PC and PE were only weak
donors. Yamashita et al. 2005 (J Biochem 137:557-67, PMID 15944408)
first reported the CoA-independent transacylation and LPL dismutase
activities of the same enzyme alongside its PLA2 and lysophospholipase
activities. So two 1-acyl LPC give one diacyl PC and one
glycerophosphocholine, with no acyl-CoA and no ATP.

What limits the step. (1) The 1-acyl LPC pool of l12_pnpla6, which this
now draws on in competition with PNPLA6 hydrolysis to
glycerophosphocholine, MBOAT2 oleoyl re-acylation (l06_scd5), LPCAT3
arachidonoyl re-acylation (l01_fads1) and MFSD2A arrivals (l12_mfsd2a),
all rationed by the one l06_scd5 proportional share. This route is
second order in LPC, so it only competes when LPC is plentiful, which is
the lysophospholipid clearance role the authors propose. (2) ER
phosphatidate, read as a regulator. The same paper reports that adding
LPA or PA markedly raises transacylation relative to lysophospholipase,
so the branch is conditional on the PA pool of l10_ctdnep1, which
CTDNEP1-recruited lipin 1 drains to DAG. PA is read, never spent: it
shifts the partition at the active site rather than entering the
product. The reported pH above 8 and elevated temperature are assay
conditions and are left out. (3) The enzyme cohort itself, the
calcium-independent ER-resident PLA2G4C that l10_pla2g4c_pi supplies,
prenylates and retires; it is empty unless that optional cohort is
supplied, and unlike cPLA2alpha it needs no calcium pulse.

The next use of the products. The PC goes to the shared unspeciated ER
pool of l01_pitpna, where PITPNA carries it to the Golgi, LRAT spends it
to esterify retinol (l11_rbp1) and ABHD3 cleaves it at sn-1
(l10_abhd3), all rationed by the one l11_rbp1 share, so retinyl ester
and Golgi PC both rise with this route. The glycerophosphocholine joins
the pool PNPLA6 fills and GPCPD1 cleaves to choline and glycerol
3-phosphate (l01_gpcpd1), which CHKA then phosphorylates, so the head
group returns toward PC synthesis while the glycerol backbone leaves the
lipid. Net across the two products: two LPC backbones become one PC
backbone and one freed head group, with no fatty acid released, which is
what distinguishes this from the hydrolytic routes.

Counts. Two 1-acyl LPC spent per cycle, one PC and one
glycerophosphocholine formed. Acyl chains are conserved in the PC, so
nothing is added to the free fatty acid ledger. Water and protons
implicit. Acyl migration on the LPC is not modeled.

Optional context. Supply 0 or 0.5 U ER-resident PLA2G4C with the
l12_pnpla6 LPC pool and no calcium pulse, then add ER phosphatidate.
Follow LPC left for PNPLA6 and MBOAT2, ER PC available to PITPNA and
LRAT, glycerophosphocholine and recovered choline. Implemented from the
equations and parse-checked only. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l10_ctdnep1 import pa as er_phosphatidate
from runs.contributions.l10_pla2g4c_pi import resident as er_resident_pla2g4c
from runs.contributions.l12_pnpla6 import gpc, lpc as er_1_acyl_lpc


class LpcDismutation(Component):
    source = (
        "R-HSA-1482816 catalyst PLA2G4C Q9UP65, deepened to its measured "
        "transacylase activity. Measured, PMID 19501189: purified human "
        "cPLA2gamma transfers an acyl group from one LPC to another to "
        "form PC, with LPC and LPE accepted as donor and acceptor and "
        "LPS, LPI and LPA refused, and LPA or PA markedly increasing "
        "transacylation over lysophospholipase. Measured, PMID 15944408: "
        "the same enzyme has CoA-independent transacylation and LPL "
        "dismutase activities, and its C-terminal processing rather than "
        "prenylation itself governs functional expression. Neither paper "
        "gives a per-enzyme turnover or a fold number for the PA effect. "
        "Borrowed: the 0.1 coefficient l10_pla2g4c_pi set for the same "
        "resident enzyme, a tenth of the recruited cPLA2alpha scale, "
        "carried here as 0.1/(U U T) because the reaction takes two LPC. "
        "What that fixed coefficient absorbs: the unknown partition at "
        "one active site between PLA2, lysophospholipase and transacylase "
        "routes. The lysophospholipase route is left to PNPLA6, which "
        "owns LPC hydrolysis in this cell, so no second owner is added "
        "for it. Assumed: a fivefold ceiling on the PA enhancement with a "
        "1 U midpoint, matching the 1 U lipid midpoints used elsewhere in "
        "the cell; the midpoint is positive so the divisor is never zero "
        "and the basal factor is 1 at zero PA. Assumed: the two 1-acyl "
        "LPC give a diacyl PC that joins the unspeciated ER pool, since "
        "the cell has no dipalmitoyl PC stock and the donor chain is not "
        "resolved. Not modeled: LPE as donor or acceptor, PC and PE as "
        "weak donors, and the mitochondrial fraction of this enzyme."
    )
    enzyme: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    enhancement = parameter(4, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    transacylate = cycle(
        rate=activity * enzyme * lyso * lyso
        * (1 + enhancement * regulator / (midpoint + regulator)),
        per_cycle=[spend(2, lyso), form(1, lipid), form(1, head)],
        publish_extent=True,
    )


# Every stock here is owned elsewhere: the resident enzyme by
# l10_pla2g4c_pi with its own supply and loss, the 1-acyl LPC and
# glycerophosphocholine by l12_pnpla6 with the l06_scd5 share on the LPC,
# the ER PC by l01_pitpna with the l11_rbp1 share, and the ER
# phosphatidate by l10_ctdnep1 with its own shared draw. This module
# declares no stock and adds no starting amount, supply or loss.
parts: tuple[Component, ...] = (
    LpcDismutation(
        enzyme=er_resident_pla2g4c, lyso=er_1_acyl_lpc, regulator=er_phosphatidate,
        lipid=er_pc, head=gpc,
    ).named("l10b_pla2g4c_lpc_transacylation"),
)
start: dict[Stock, Quantity] = {}
