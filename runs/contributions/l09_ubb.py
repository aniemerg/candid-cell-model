"""R-HSA-8853529, PMID 26235645 HeLa and precursor processing
assays. Select post-translational UCHL3 trimming before USP5 or
OTULIN cleavage. P0CG47 human UBB contains three Ub units and one
terminal cysteine. Keep peptide-linked chains distinct from free
K48 and K63 chains. No extra Ub on removal of the extension.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cth import cysteine
from runs.contributions.l09_ankzf1 import FreeChainRecovery, usp5
from runs.contributions.l09_uchl3 import Deconjugation, active, ubiquitin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LinearCleavage(FreeChainRecovery):
    source = (
        "Borrow 1/(U T) per cleavage from free K48 recovery as "
        "an illustrative scale. Either linear trimer cut gives "
        "one monomer and one dimer. Water buffered."
    )


precursor = cell.stock(cytosol, "intact_ubb", U)
tri = cell.stock(cytosol, "free_linear_triub", U)
di = cell.stock(cytosol, "free_linear_diub", U)
otulin = cell.stock(cytosol, "active_otulin", U)
parts: tuple[Component, ...] = (
    Deconjugation(enzyme=active, adduct=precursor, peptide=cysteine,
                  free=tri).named("trim_ubb_extension"),
    LinearCleavage(enzyme=usp5, tri=tri, di=di, monomer=ubiquitin).named("usp5_linear_cuts"),
    LinearCleavage(enzyme=otulin, tri=tri, di=di, monomer=ubiquitin).named("otulin_linear_cuts"),
    Access(pool=tri).named("linear_triub_access"),
    Access(pool=di).named("linear_diub_access"),
    synthesis(otulin, 0.1 * U / T, source="Assume 1 U steady activity as for USP5."),
    degradation(otulin, 0.1 / T, source="Borrow 10 T USP5 lifetime."),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, tri: 0 * U, di: 0 * U, otulin: 1 * U}
