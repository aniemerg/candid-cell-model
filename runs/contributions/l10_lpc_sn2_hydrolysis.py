"""R-HSA-1482612. The 2-acyl LPC also goes to glycerophosphocholine.

l12_pnpla6 hydrolyses LPC to glycerophosphocholine but says which isomer
it means: "Follow just the terminal hydrolysis of 1-acyl species". The
2-acyl isomer is in the cell too. l11_rbp1 makes it as LRAT's residual
product when retinol is esterified from ER phosphatidylcholine, l08_rbp2
makes it again on the enterocyte route, and until now its only fate was
spontaneous migration to the 1-acyl pool in l01_lpc, at the 9:1
equilibrium that module borrows. This is the branch that competes with
that migration.

What limits the step and what the change reaches: the 2-acyl pool is fed
only by retinol esterification, so this hydrolysis is gated by the
retinol pulse that drives LRAT, and it draws on the same pool the
migration does, so a run with this enzyme present sends part of the LRAT
by-product straight to glycerophosphocholine instead of into the 1-acyl
inventory that PNPLA6 hydrolyses and that MBOAT2 and the l06_scd5
consumers compete for. The glycerophosphocholine is the pool GPCPD1
(l01_gpcpd1) splits into free choline and glycerol 3-phosphate, so the
head group returns to choline kinase and to the glycerophosphate pool,
and the released chain joins the same cytosolic acyl ledger the 1-acyl
route fills.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_rbp1 import lpc as sn2
from runs.contributions.l12_pnpla6 import LpcHydrolysis, acid, gpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SnTwoLysophospholipase(LpcHydrolysis):
    source = (
        "Measured: Reactome R-HSA-1482612, '2-acyl LPC is hydrolyzed to "
        "GPCho by PLA2[8]', the 2-acyl partner of R-HSA-1482685, which "
        "l12_pnpla6 covers for the 1-acyl isomer with PNPLA6. The catalyst "
        "is a set, not one protein. Its references cover two families: "
        "Yamashita et al. 2009 Biochim Biophys Acta 1791:1011 (PMID "
        "19501189) and 2005 J Biochem 137:557 (PMID 15944408) characterize "
        "the lysophospholipase and transacylation activities of human group "
        "IVC phospholipase A2 (cPLA2gamma) and its subcellular "
        "localization, Ghomashchi et al. 2010 J Biol Chem 285:36100 (PMID "
        "20705608) the interfacial kinetics of group IVB and the other "
        "cPLA2 isoforms, and Xu et al. 2009 FEBS J 276:175 (PMID 19019078) "
        "identify the phospholipase B precursor in human neutrophils, the "
        "PLBD1 named in the packet. "
        "Borrowed: the whole equation, the 1/(U T) coefficient and the "
        "one-GPC-and-one-acid stoichiometry from the 1-acyl hydrolysis in "
        "l12_pnpla6, which this subclasses, together with its "
        "glycerophosphocholine and released-acid pools, so the two isomers "
        "differ here only in substrate and enzyme and can be compared "
        "directly. Water and protons buffered and chain lengths pooled, as "
        "there. "
        "Assumed: one pooled cohort for the catalyst set. Reactome does not "
        "resolve it, the cited work spans the cPLA2 group and PLBD1, and "
        "PLBD1 is a lysosomal proenzyme while this cell has neither a "
        "lysosomal LPC pool nor a producer for one, so resolving the set "
        "would mean inventing a compartment and its contents. One cytosolic "
        "cohort stands for whichever member acts on the ER-facing 2-acyl "
        "pool, and its amount absorbs that choice. Also assumed: the same "
        "coefficient as the 1-acyl route, no isomer preference being "
        "transferred from the cited kinetics; the transacylation activity "
        "Yamashita et al. report for cPLA2gamma is a second fate of the "
        "same substrate and is not represented, which overstates how much "
        "of the pool reaches glycerophosphocholine. The enzyme is retained."
    )


enzyme = cell.stock(cytosol, "active_lysophospholipase", U)
# The 2-acyl LPC is now drawn by this hydrolysis and by the migration to the
# 1-acyl pool in l01_lpc, so it gains the allocation policy it lacked; that is
# in its owner l11_rbp1, which declares it, and no import was added there that
# points back here. The enzyme cohort has one draw, its own loss, and the
# glycerophosphocholine and acid pools belong to l12_pnpla6 and are only filled.
parts: tuple[Component, ...] = (
    SnTwoLysophospholipase(enzyme=enzyme, substrate=sn2, head=gpc,
                           acid=acid).named("l10_sn2_lpc_hydrolysis"),
    synthesis(enzyme, 0 * U / T, source=(
        "Optional cohort, starting empty, so the reference cell keeps the 9:1 "
        "migration of l01_lpc as the only fate of the 2-acyl isomer and a run "
        "that supplies this enzyme is the comparison. Its abundance is unknown "
        "rather than zero: the catalyst is an unresolved set and no copy number "
        "for the acting member is transferred. Replace with a Translation when "
        "a specific lysophospholipase is resolved, as l12_pnpla6 does for "
        "PNPLA6."
    )),
    degradation(enzyme, 0.02 / T, source=(
        "Borrow the slow membrane turnover l12_pnpla6 assumes for PNPLA6, a 50 T "
        "mean lifetime, so the two LPC hydrolases retire alike. No measured "
        "half-life is used."
    )),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
