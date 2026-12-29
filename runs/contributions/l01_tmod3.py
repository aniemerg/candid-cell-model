"""Q9NYL9. Compare TMOD1 end occupancy and ACTB addition at matched
total actin with optional TMOD3. Include one actin per soluble pair,
three per capped patch and one shared end per cap across isoforms.
Assume mutually exclusive binding and no monomer transfer to ends.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_tmod2 import PointedEndCap, filament, opportunities
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tmod3Cap(PointedEndCap):
    source = ("Q9NYL9. Borrow TMOD2 terminal triplet and 4 T cap residence. "
              "Shared opportunity allocation from l12_tmod1.")


class Tmod3Monomer(SkaPairing):
    source = ("PMID 17012745, in vitro 1:1 monomer binding, comparable "
              "affinity to end capping. Assume similar scale on ACTB, "
              "1/(U T) association and 2 T dwell. Ignore nucleotide state.")


free = cell.stock(cytosol, "tmod3_free", U)
pair = cell.stock(cytosol, "tmod3_g_actb", U)
capped = cell.stock(cytosol, "tmod3_capped_triplets", U)
parts: tuple[Component, ...] = (
    Tmod3Cap(exposed=filament, free=free, opportunities=opportunities, capped=capped),
    Tmod3Monomer(first=free, second=actb_protein, pair=pair),
    Access(pool=free).named("tmod3_access"),
    synthesis(free, 0 * U / T, source="Optional mature TMOD3 supply."),
    degradation(free, 0.05 / T, source="Match TMOD1 free lifetime. No hour conversion."),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, capped: 0 * U}
