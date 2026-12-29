"""An AP-2alpha dimer and YY1 on the ERBB2 promoter supply new receptor.

R-HSA-8864453. PMID 15870067 (mammary cancer lines, endogenous
interaction and chromatin immunoprecipitation in BT-474, reporters
in HepG2 and HCT116) found YY1 enhancing AP-2alpha activation of
the ERBB2 promoter through an AP-2 site, loss of that with a
C-terminally truncated YY1 or YY1 antisense, and both factors on
the proximal promoter. PMID 8895516 is the event reference for AP-2
family control of ERBB2. The abstract gives no fold change and
does not say whether YY1 acts without AP-2.

Newly made ERBB2 in the ER (l02_muc4) had no source. Add one ERBB2
promoter bound by the AP-2alpha homodimer of l07_tfap2a. TFAP2B and
TFAP2C are not in the cell. The occupied promoter then holds one
YY1. YY1 had no stock, so add a standing nuclear pool of 1 U with
assumed 20 T turnover for this ubiquitous factor. Both occupied
states are productive. The YY1-bound state has twice the weight,
an assumed form of the enhancement with no measured ratio. YY1
without AP-2 is not modeled, unknown and not zero. One receptor
per completed translation on shared ribosomes enters the ER pool,
with membrane insertion absorbed. Its MUC4 pairing, COPII exit and
surface delivery stay with their owner.

Compare AP-2alpha low and high, and YY1 at 0 and 1 U. Follow new
ER ERBB2, COPII left for other cargo, basolateral HER2 and its
HER3 pairs. The dimer held here is lost to the CDH1, TGFA, CGA,
ESR1 and VEGFA footprints. Count one dimer per occupied promoter
and one YY1 per enhanced promoter. AP-2alpha supply is optional, so
this stays conditional. Surface HER2 has no basal loss with its
owner, so a long AP-2alpha comparison accumulates receptor. That is
a limit of the receiving pool, not a prediction. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_muc4 import receptor
from runs.contributions.l02_myb_col1a2 import CollagenMybOutput
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tfap2a import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Ap2ErbbSite(PromoterBinding):
    source = "PMID 15870067 chromatin immunoprecipitation. Borrow open-dependent 1/(U T) binding and 2 T residence."


class Yy1Contact(NucleosomeContact):
    source = "PMID 15870067 for YY1 with AP-2 on the promoter. Assume 1/(U T) contact and 2 T residence."


class Ap2Output(MNTTemplate):
    source = "PMID 8895516 for direction. Borrow the background Pol II completion share and rapid export."


class EnhancedOutput(CollagenMybOutput):
    source = "PMID 15870067 for enhancement by YY1. Assume twice the AP-2-only weight. No measured fold."


site, occupied, enhanced, yy1 = (cell.stock(nucleus, key, U) for key in (
    "erbb2_promoter", "erbb2_promoter_tfap2a_dimer", "erbb2_promoter_tfap2a_dimer_yy1", "available_yy1",
))
message, inactive, engaged = (
    cell.stock(cytosol, "erbb2_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
# The dimer keeps its one policy in l07_tfap2a and new ER ERBB2 its one in
# l02_muc4. Free YY1 and the AP-2-bound promoter are each drawn twice here.
parts: tuple[Component, ...] = (
    synthesis(yy1, 0.05 * U / T, source="Assume replacement of a 1 U standing nuclear pool."),
    degradation(yy1, 0.05 / T, source="Assume a 20 T free nuclear lifetime. Not measured here."),
    RemodelerAccess(pool=yy1).named("l07_yy1_access"),
    Ap2ErbbSite(free=dimer, vacant=site, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l07_erbb2_tfap2a_site"),
    RemodelerAccess(pool=occupied).named("l07_erbb2_tfap2a_access"),
    Yy1Contact(reader=yy1, free=occupied, bound=enhanced).named("l07_erbb2_yy1_contact"),
    Ap2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=occupied, message=message).named("l07_erbb2_tfap2a_output"),
    EnhancedOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   occupied=enhanced, message=message).named("l07_erbb2_yy1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_erbb2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=receptor).named("l07_translate_new_erbb2"),
)
# Borrow the 0.001 U template weight of other single promoters.
start: dict[Stock, Quantity] = {
    site: 0.001 * U, occupied: 0 * U, enhanced: 0 * U, yy1: 1 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}
