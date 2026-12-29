"""Q92569 p55 gamma, the third regulatory subunit in the R-HSA-1676048
catalyst group, and the partner it takes away from p85 beta.

R-HSA-1676048, "PI(4,5)P2 is phosphorylated to PI(3,4,5)P3 by PIK3C[1] at
the plasma membrane", names PIK3R2, PIK3R3, PIK3R5 and PIK3R6 in its
catalyst group. PIK3R2 is in the cell (l10_pik3r2), PIK3R5 and PIK3R6 are
in the cell (l06_pik3r5, l06_pik3r6, l02b_pik3r6_rras). PIK3R3 is the one
member with no cohort, and it is the member that makes the free catalytic
subunit limiting: p55 gamma and p85 beta bind the same inter-SH2 surface
of the same p110, so a cell holding both does not get a class IA
holoenzyme for each regulatory subunit it makes.

The question in two parts. Enzyme and form: not a lipid kinase of its own
but the 55 kDa regulatory subunit, which lacks the SH3 and BCR-homology
region of p85 and carries a unique 34-residue N-terminal extension in its
place (Pons et al. 1995, Mol Cell Biol 15:4453-65, PMID 7542745, which
cloned p55PIK and showed it associates with p110 and with tyrosine
phosphoproteins through its two SH2 domains). Downstream, two shared
quantities see it. It draws on free_p110_alpha, which l10_pik3r2 declares,
owns and spends in BetaAssembly, so adding p55 gamma lowers the assembled
p85 beta holoenzyme at matched p110 input. And unpaired p55 gamma docks on
the same accessible IRS1 pY612 site that l01_tns2 marks, shielding it from
the productive irs1_py612_pi3k state, so l01_tns2's InsulinDockingSite
makes less pip3 and everything that reads the l06_tek PIP3 pool, ARAP2 and
AKT among them, sees the drop.

Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_tns2 import EffectorBinding, free, marked
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pik3r2 import alpha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GammaAssembly(Component):
    source = (
        "Measured: PMID 7542745 (Pons et al. 1995, Mol Cell Biol "
        "15:4453-65) shows p55PIK associates with p110 through its "
        "inter-SH2 region and reconstitutes lipid kinase activity, so the "
        "same catalytic subunit serves both regulatory isoforms. Borrowed: "
        "the 1/(U T) pairing constant and the stable-pair treatment come "
        "from l10_pik3r2 BetaAssembly, which borrowed them from "
        "l12_pdgfra over a short pulse. Assumed: no isoform preference "
        "between p55 gamma and p85 beta for p110 alpha, since no measured "
        "relative affinity was found; this is the replaceable step, and "
        "an affinity ratio enters here as a separate constant. The product "
        "enters the shared class IA pool l12_pdgfra owns, so an assembled "
        "p55 gamma holoenzyme is recruited by any marked receptor tail."
    )
    regulatory: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=association * regulatory * catalytic,
                 per_cycle=[move(1, regulatory, assembled), spend(1, catalytic)],
                 publish_extent=True)


class GammaOccupancy(EffectorBinding):
    source = (
        "Measured: PMID 9415396 (Mol Endocrinol 11:1911-23, 1997) shows "
        "wild type and dominant-negative p55PIK associate with IRS1 in "
        "IGF-1 signaling, so unpaired p55 gamma reaches the same docking "
        "protein. Assumed: it recognizes the accessible pY612 site "
        "l01_tns2 marks and shields it, with the 1/(U T) capture and 2 T "
        "dwell inherited from EffectorBinding, and loads no p110 until it "
        "lets go. The site is held, not consumed, and returns to marked."
    )


gamma, held = states = tuple(cell.stock(cytosol, key, U) for key in (
    "free_p55_gamma", "irs1_py612_unpaired_p55_gamma",
))
parts: tuple[Component, ...] = (
    GammaAssembly(regulatory=gamma, catalytic=alpha,
                  assembled=free).named("l10b_pik3r3_assembly"),
    GammaOccupancy(site=marked, free=gamma, bound=held).named("l10b_pik3r3_irs1"),
    Access(pool=gamma).named("l10b_p55_gamma_access"),
    synthesis(gamma, 0 * U / T,
              source="Optional unassembled p55 gamma supply, as l10_pik3r2 "
                     "gives p85 beta. A rate here absorbs PIK3R3 "
                     "transcription and translation, which this cell does "
                     "not carry; no Translation makes this protein."),
    degradation(gamma, 0.1 / T,
                source="Borrowed: 10 T free lifetime from the p85 beta "
                       "cohort in l10_pik3r2. Assembled and site-bound "
                       "forms are protected, as there."),
)
# Zero is the unsupplied-cohort convention of l10_pik3r2, not a claim that
# the cell holds no p55 gamma. Niu et al. (PMID 35579278) report PIK3R2 at
# 8.47e+03 copies per hepatocyte; no verified PIK3R3 row was read, so no
# starting amount is inferred from it.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
