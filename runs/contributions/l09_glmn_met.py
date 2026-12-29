"""The inactive HGF receptor holds GLMN, and only free GLMN helps S6K.

Q92990, PMID 11571281 (Grisendi et al. 2001, J Biol Chem; human cells with
binding assays): FAP68, the protein now called glomulin, interacts with the
inactive HGF receptor, either kinase-defective or dephosphorylated wild type,
is coimmunoprecipitated with the receptor without stimulus but not after HGF,
and free FAP68 stimulates p70 S6 kinase, while the nonphosphorylated receptor
prevents that stimulation. The GO rows give positive regulation of
phosphorylation and HGF receptor binding from that study.

l10_srpx2 keeps the free surface MET that HGF binds and the phosphorylated
receptor that follows, and l09_glmn keeps a nuclear glomulin that masks the
RBX1 of SCF-FBXW7. Add the cytosolic arm: a cytosolic glomulin cohort binds
free surface MET, so a receptor holding it cannot take HGF and the protein
cannot act, and l09_rheb_s6k2 now reads the free pool as the stimulator of
S6K activation.

So the resting receptor is a sink that decides how much glomulin is free, an
HGF pulse releases it as the receptor leaves the free pool, and the ribosomal
S6 kinase output of l06_s6k2_rps6 follows. The cohort starts at zero, so the
default cell is unchanged.

The receptor here is the unliganded, unphosphorylated one; the paper's
release on phosphorylation appears as the complex being unable to proceed and
having to let go first. The nuclear glomulin of l09_glmn is a separate
cohort. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_srpx2 import met
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReceptorSequestration(InhibitorBinding):
    source = (
        "PMID 11571281 for the contact, its loss on phosphorylation and the "
        "stimulatory activity of the free protein. No affinity or rate is "
        "reported. Borrow the 1/(U T) capture and 2 T residence that this "
        "cell uses for such contacts, as l09_glmn does for the RBX1 mask. "
        "One glomulin per receptor. Assume the complex must release the "
        "protein before HGF binds, which is the limiting case of the "
        "reported preference for the inactive receptor."
    )


glmn = cell.stock(cytosol, "cytosolic_glmn", U)
held = cell.stock(cytosol, "glmn_surface_met", U)
# Free surface MET keeps its declaration, start and policy in l10_srpx2.
parts: tuple[Component, ...] = (
    ReceptorSequestration(inhibitor=glmn, partner=met, bound=held).named("l09_glmn_holds_met"),
    Access(pool=glmn).named("l09_cytosolic_glmn_access"),
    Access(pool=held).named("l09_glmn_surface_met_access"),
    synthesis(glmn, 0 * U / T, source="Optional cytosolic glomulin cohort."),
    degradation(glmn, 0.1 / T, source="Borrow the 10 T free lifetime of nuclear GLMN in l09_glmn."),
)
# Each held unit counts one glomulin and one surface receptor.
start: dict[Stock, Quantity] = {glmn: 0 * U, held: 0 * U}
