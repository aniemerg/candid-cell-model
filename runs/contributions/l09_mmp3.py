"""R-HSA-2514772 and R-HSA-2534248. PMID 10229672 includes
MMP3 in the fibrillin panel. Select extracellular stromelysin-1
without inferring extracellular access for lysosomal cathepsins.
PMID 9148753 reports decorin cleavage efficiency similar to MMP2
and TGF-beta1 release. Compare liberation of retained ligand with
and without free fibrillin sites sequestering active MMP3.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_fbn1_cut import MicrofibrilDisruption, sites, disrupted
from runs.contributions.l09_dcn_mmp7 import DecorinMobilization, dcn, complexed, ligand
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


active = cell.stock(cytosol, "extracellular_active_mmp3", U)
held = cell.stock(cytosol, "matrix_mmp3_fibrillin1_sites", U)
fragments = cell.stock(cytosol, "matrix_mmp3_dcn_fragment_sets", U)
# Match MMP2 for both comparisons. Held counts as one enzyme and
# one fibrillin site. Free enzyme can also clear one DCN core per cut.
parts: tuple[Component, ...] = (
    MicrofibrilDisruption(free=active, substrate=sites, held=held,
                          product=disrupted).named("fbn1_mmp3"),
    DecorinMobilization(enzyme=active, free=dcn, complexed=complexed, ligand=ligand,
                        fragments=fragments).named("dcn_mmp3"),
    Access(pool=active).named("matrix_mmp3_access"),
    synthesis(active, 0 * U / T, source="Optional extracellular active enzyme input."),
    degradation(active, 0.05 / T, source="Borrow MMP12 free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, held, fragments)}
