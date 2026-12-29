"""Q99218. Secreted AMELY as a substrate of enamel MMP20.

PMID 1734713 (Salido 1992): the Y-linked amelogenin gene is
transcribed in developing male tooth buds, with splicing that
differs from the X-linked gene. PMID 10096449 (Ryu 1999, recombinant
pig enamelysin catalytic domain with pig and mouse amelogenins):
MMP-20 cuts amelogenin into the major products found in vivo,
including a 2-148 form that lacks the C-terminal end. Borrowed for
human AMELY by sequence family. No kinetic constants supplied.

Physical step. The intact chain is the form laid down between
growing crystallites, and MMP20 trimming is the step that changes
it during the secretory stage. A supplied ER cohort leaves on
shared COPII, reaches the enamel space and is captured by active
MMP20 of l09_mmp20. The enzyme is held until the cut and then
returns with one trimmed product and one C-terminal peptide.

Second mechanism. The same MMP20 processes ameloblastin in
l02_ambn and sheds E-cadherin in l09_mmp20, so AMELY load delays
both. Compare AMBN products, CDH1 ectodomain release and free MMP20
at matched MMP20 as the AMELY cohort varies.

Assumed: one effective first cut, later trimming, KLK4 and
self-assembly unresolved. The cell has no enamel mineral stock, so
crystal growth is not represented and the trimmed product is the
readout. Conditional on a supplied secretory ameloblast cohort. All
pools start empty. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_tectb import delivery
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_mmp20 import active as mmp20
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AmelogeninProcessing(AggrecanCollagenase):
    source = (
        "PMID 10096449. Use the l02_ambn scales, 1/(U T) encounter and "
        "5 T bound residence, so both enamel substrates compete on "
        "equal terms. One active MMP20 returns per committed cut. "
        "Water buffered."
    )


chain, membrane = delivery("amely", "outside")
occupied, trimmed, peptide = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mmp20_amely", "amely_n_product", "amely_c_peptide",
))
parts: tuple[Component, ...] = (
    synthesis(chain[0], 0 * U / T, source="Optional folded ER AMELY supply in a male ameloblast."),
    *membrane,
    Access(pool=chain[-1]).named("l02b_outside_amely_access"),
    AmelogeninProcessing(enzyme=mmp20, substrate=chain[-1], bound=occupied, residual=trimmed,
                         released=peptide).named("l02b_mmp20_amely_processing"),
    degradation(chain[-1], 0.05 / T, source="Assume a 20 T extracellular lifetime for uncut chain."),
)
# Occupied counts once toward MMP20 and once toward intact AMELY.
# Each cut adds one trimmed product and one C-terminal peptide.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*chain, *states)}
