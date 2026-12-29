"""HLCS loads biotin onto the PCCA precursor in the cytosol, before
import, so the acceptor domain is what limits the step
(R-HSA-2993447, Reactome human release 99, "HLCS biotinylates
6x(PCCA:PCCB)").

What this adds, and why it is not the step already present. Matrix HLCS
loading of imported apo-PCCA is in l03_hlcs, MCC and PC loading from
the same biotinyl-AMP in l03_hlcs_mcc and l03_pc, cytosolic ACC2
loading in l06_hlcs_acc2, assembly in l03_pccb, retirement in
l09_pcc_loss, and the biotin cycle that refills the matrix pool in
l03_matrix_btd, l03_biotin_entry and l08_biotin. The one branch the
cell left out is the one Reactome curates: it places this reaction in
the cytosol, and l03_pcc_import states the choice explicitly -- it saw
that PMID 2071602 supports import of both unmodified and biotin-loaded
PCCA precursor in rat liver cells, and restricted the human comparison
to apo import followed by matrix loading. Human kinetics now favour the
other branch as well, so run both and let the comparison decide.

The limiting partner, measured. Ingaramo and Beckett 2012, J Biol Chem,
PMID 22123817 (one of this event's own references) measured
HLCS-catalysed biotin transfer to the minimal BCCP acceptor fragments
of all five human carboxylases by single-turnover stopped-flow and
quench-flow. Biotinylation of the propionyl-CoA carboxylase, pyruvate
carboxylase and methylcrotonoyl-CoA carboxylase fragments is fast and
limited by the bimolecular association rate of enzyme with substrate --
no saturation in the accessible range. Biotinylation of the ACC1 and
ACC2 fragments, which are the ones HLCS meets in the cytoplasm, is slow
and hyperbolic in substrate concentration. The authors read the
correlation as mitochondrial carboxylase sequences having evolved fast
association so that biotinylation happens before mitochondrial import,
and as HLCS specificity setting biotin distribution among the
carboxylases. So the acceptor domain, not biotin or ATP, is what limits
this transfer, and the same cytosolic biotinyl-AMP serves a fast
mitochondrial acceptor and a slow cytosolic one.

Measured, borrowed and assumed. Measured: the molecular form -- second
order in acceptor with no saturation term for the mitochondrial
fragment -- and that it is the fast branch. The abstract reports no rate
constant, so the coefficient is borrowed, not measured: 1/(U T), the
same value l03_hlcs uses for matrix PCCA transfer and l03_hlcs_mcc for
MCC, which keeps one scale across every mitochondrial acceptor as the
measurement implies. The ten-fold slower 0.1/(U T) that l06_hlcs_acc2
already assumes for ACC2 happens to match the measured direction. What
the one coefficient absorbs: HLCS isoform composition (PMID 9630604
finds three cytosolic HLCS proteins of 86, 82 and 76 kDa from Met1,
Met7 and Met58, and PMID 20153287 finds all isoforms predominantly
non-nuclear with only Met58 also nuclear), chaperone occupancy of the
precursor, and any difference between a minimal BCCP fragment and the
full-length precursor -- a fragment is the measured substrate, and the
whole precursor could associate more slowly.

What changes over time, and what another component sees. The cytosolic
PCCA precursor that l03_pcc_import translates now has two fates: import
as apo, as before, or biotinylation here and import of the loaded chain.
Opposing changes on each side: cytosolic biotinyl-AMP and apo precursor
fall while loaded precursor and AMP rise, then the loaded precursor
falls as the matrix pool of biotinylated PCCA rises. Downstream of the
matrix side, biotinylated PCCA is what l03_pccb recruits six at a time
onto the PCCB hexamer, and the holoenzyme carboxylates propionyl-CoA
toward methylmalonyl- and succinyl-CoA in l10_propionyl. Downstream of
the cytosolic side, this route competes with apo-ACC2 for the one
cytosolic HLCS and its biotinyl-AMP (l06_hlcs_acc2), so malonyl-CoA
production and the CPT1 brake it sets respond; it competes with apo
import for the same precursor, leaving matrix HLCS less apo-PCCA; and
it spares matrix biotin, which l03_hlcs_mcc and l03_pc then keep for
MCC and PC. The import legs reuse the same TOM, TIM23-PAM and MPP
machinery as every other matrix cargo, so one more cargo competes there
too.

Conditional on cell state: nothing happens without a translated PCCA
precursor and without cytosolic biotinyl-AMP, which needs cytosolic
biotin, ATP and HLCS. In the reference cell the cytosolic biotin pool
starts empty, so this route is silent until biotin is supplied, exactly
as l03_biotin_entry describes for the matrix branch. Zero starting
amounts mean no loaded precursor present, not an unknown amount.

Material: one biotin leaves biotinyl-AMP and stays covalently on the
chain through import, so it is counted on the protein and not in either
free vitamin pool; one AMP is released in the cytosol; HLCS is returned
free. Reactome's stoichiometry of six biotin, six ATP, six PPi and six
AMP per dodecamer is the same per-subunit accounting as here, since
l03_pccb takes six alpha per holoenzyme.

A stated gap, not a result: PMID 22123817 also shows the ACC branch is
hyperbolic rather than bimolecular, which l06_hlcs_acc2 has not adopted;
the abstract gives no half-saturation, so changing that form would mean
inventing its one new parameter, and it belongs to that owner. This
module touches that file only to publish the allocation of the
biotinyl-AMP both branches now draw on.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter
from runs.contributions.l03_hlcs_mcc import MCCBiotinTransfer
from runs.contributions.l03_pcc_import import precursors
from runs.contributions.l03_pccb import alpha
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l06_hlcs_acc2 import amp, bound, ligase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrecursorBiotinTransfer(MCCBiotinTransfer):
    """Same transfer step as the MCC acceptor, on the cytosolic side.

    Reuses l03_hlcs_mcc rather than copying the cycle: one biotin moves
    from the HLCS-biotinyl-AMP intermediate to the acceptor lysine, AMP
    is released and the ligase is returned free. Second order in
    acceptor with no saturation, as measured.
    """

    source = (
        "PMID 22123817, human HLCS single-turnover transfer to minimal "
        "BCCP fragments: the PCC fragment is fast and limited by "
        "bimolecular association, with no saturation, unlike the "
        "hyperbolic ACC1 and ACC2 branches. Borrow the 1/(U T) "
        "coefficient l03_hlcs and l03_hlcs_mcc already use for the "
        "mitochondrial acceptors; the abstract reports no constant."
    )
    k = parameter(1 / (U * T), nonnegative=True)


loaded = cell.stock(cytosol, "biotinylated_pcca_precursor", U)
transfer = PrecursorBiotinTransfer(
    ligase=ligase, complexed=bound, apo=precursors["pcca"], holo=loaded, amp=amp,
).named("l08_pcca_precursor_biotin_transfer")
# Reuse the TFAM import chain for the loaded chain, as l03_pcc_import
# does for the apo one. The mature product is the matrix biotinylated
# PCCA that l03_pccb recruits, so no second matrix loading step runs.
delivery, delivery_start = matrix_delivery("holo_pcca", loaded, alpha)
parts: tuple[Component, ...] = (
    transfer, *delivery,
    Access(pool=loaded).named("l08_biotinylated_pcca_precursor_access"),
)
# Illustrative: supply cytosolic biotin and PCCA message, then compare
# assembled PCC and succinyl-CoA output with this transfer present
# against the apo-import-only reference, watching apo-ACC2 loading and
# malonyl-CoA for the cost on the cytosolic side. Count each biotin once
# across free vitamin, biotinyl-AMP, the loaded precursor and the six
# sites of each assembled holoenzyme.
start: dict[Stock, Quantity] = {loaded: 0 * U, **delivery_start}
