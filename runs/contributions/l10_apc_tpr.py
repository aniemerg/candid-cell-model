"""R-HSA-174132. CDK1 and PLK1 together mark the APC/C TPR subunits.

l09_anapc1 carries the last step of this event, the APC1 loop mark that
licenses CDC20 binding, and supplies the complex already primed at every
other site: its `apc_c_primed_apc1_loop` pool starts empty and nothing
makes it. This is what makes it. Reactome names more than APC1 for this
reaction, "the Apc1 and the tetratricopeptide repeat (TPR) subunits
Cdc27, Cdc16, Cdc23 and Apc7 are phosphorylated and ... the Cdk1 and Plk1
kinases may play a role", so the TPR group and the second kinase are the
part that was missing.

Two marks, in order: cyclin B1-CDK1 first, then PLK1 on the CDK1-marked
complex, which is the joint activation Golan et al. measured. The product
is l09_anapc1's primed pool, so the chain now runs from an unphosphorylated
complex through the TPR marks and the APC1 loop to `apc_before_cdc20`,
where l09_cdc27 binds CDC20.

What distinguishes each form: only the CDK1-marked complex is a PLK1
substrate here, and only the doubly marked one can take the APC1 loop
mark. Neither kinase alone licenses the complex, which is the point of
the joint requirement. Both are optional cohorts that start empty, so the
whole route is a comparison against the assembly route in l09_cdc27,
which assumes its sites already marked; with no kinase cohort and no
supplied complex nothing here runs and no competent APC/C is
double-counted.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_gravin import free as plk1
from runs.contributions.l06_ireb2 import pair as cdk1
from runs.contributions.l09_anapc1 import primed
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class TprPhosphorylation(Component):
    source = (
        "Measured: Reactome R-HSA-174132, 'Free APC/C phosphorylated by "
        "Cyclin B:Cdc2', whose summation names Apc1 and the TPR subunits "
        "CDC27, CDC16, CDC23 and APC7 as phosphorylated and both CDK1 and "
        "PLK1 as possible kinases, with CCNB1:p-T161-CDK1 as the listed "
        "catalyst. Golan et al. 2002 J Biol Chem 277:15552 (PMID 11859075) "
        "report that the cyclin-ubiquitin ligase activity of the "
        "cyclosome/APC is jointly activated by CDK1-cyclin B and Plk, which "
        "is why two marks in order are written rather than one. Kraft et "
        "al. 2003 EMBO J 22:6598 (PMID 14657031) is the event's other "
        "reference, on mitotic regulation of the human APC/C by "
        "phosphorylation. Reactome itself records that the essential sites "
        "and the responsible kinases are not known with certainty. "
        "Borrowed: the active cyclin B1-CDK1 pool of l06_ireb2 and the "
        "optional PLK1 cohort of l01_gravin; the 1/(U^2 T) transfer scale, "
        "the one-ATP-per-mark form and the retention of the phosphate "
        "through to CDC20 binding, all from the APC1 licensing in "
        "l09_anapc1, which this feeds. "
        "Assumed: the order, the lumping and the compartment. One effective "
        "mark stands for the whole TPR group rather than four subunits, "
        "since neither the sites nor their order is established. This is the "
        "CDK1-first order; R-HSA-174119 gives PLK1 the same free complex as "
        "substrate, and that other order is in l10_apc_plk1, so between them "
        "the two marks are random rather than sequential. Two ATP are spent "
        "and two phosphates "
        "stay on the complex; no reversal is written, following l09_anapc1, "
        "which omits it for the same short post-envelope-breakdown window, "
        "so a run that needs mitotic exit needs a phosphatase added. "
        "Reactome places the complex in the nucleoplasm; this cell keeps its "
        "APC/C pools cytosolic after l09_cdc27 and l09_anapc1 and uses the "
        "cytosolic kinase pool for the same reason, which collapses that "
        "distinction. Both kinases are retained."
    )
    kinase: Stock = reads_amount(U)
    polo: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    assisted = parameter(1 / (U * U * T), nonnegative=True)
    first = cycle(
        rate=transfer * kinase * bare * atp,
        per_cycle=[move(1, bare, marked), move(1, atp, adp)], publish_extent=True,
    )
    second = cycle(
        rate=assisted * polo * marked * atp,
        per_cycle=[move(1, marked, licensed), move(1, atp, adp)], publish_extent=True,
    )


bare = cell.stock(cytosol, "apc_c_unphosphorylated", U)
marked = cell.stock(cytosol, "apc_c_tpr_cdk1_marked", U)
# The free complex is drawn by the CDK1 mark here and by the PLK1 mark of the
# other order in l10_apc_plk1, so its one allocation policy lives here, where it
# is declared. The CDK1-marked state has a single draw, and the primed pool
# this fills has one of its own, the APC1 licensing in l09_anapc1. Cytosolic ATP
# keeps its policy in l10_exchange and the kinase pool its own in l06_ireb2.
# One complex is counted once through every state and no subunit leaves it.
parts: tuple[Component, ...] = (
    TprPhosphorylation(kinase=cdk1, polo=plk1, bare=bare, marked=marked, licensed=primed,
                       atp=atp_c, adp=adp_c).named("l10_apc_tpr_phosphorylation"),
    Access(pool=bare).named("l10_apc_c_unphosphorylated_access"),
    synthesis(bare, 0 * U / T, source=(
        "Optional cohort of assembled but unphosphorylated APC/C, starting empty. "
        "Assembly from subunits is l09_cdc27's route and that route assumes its "
        "sites already marked, so supplying this pool at a non-zero rate in the "
        "same run would count competent complexes twice; it is a switch for the "
        "comparison, and its being zero is a choice, not a measurement. Hepatocyte "
        "ANAPC1 at 1.35e4 copies per cell (Niu et al., PMID 35579278) gives a total "
        "abundance but cannot say what fraction is assembled and unphosphorylated "
        "in mitosis, so it is not scaled to U here."
    )),
)
start: dict[Stock, Quantity] = {bare: 0 * U, marked: 0 * U}
