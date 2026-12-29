"""Human-GEM MAR07578 nonbisected cohort. Distinct from MAR07586 with a bisecting residue. Select lysosomal CTBS Q01459, PMID
2531691 and NCBI Gene 1486. Keep cytosolic ENGASE separate.
Assume free defucosylated Man3GlcNAc4 with both terminal GlcNAc
exposed. Select reducing-end removal before Hex B arm cleavage
as a conditional order (PMID 3149519).

Compare GA2 turnover at fixed Hex B with varying CTBS supply.
One reducing GlcNAc enters the existing lysosomal export pool,
two more enter after arm trimming, one stays on Man3. No extra
import of this post-proteolysis lysosomal pulse from the cytosol.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_hexb_arms import two
from runs.contributions.l03_ctbs import Chitobiase, active, lumen, lysosome
from runs.nuclear_inventory import cell


class TwoArmCoreCleavage(Chitobiase):
    source = "Assume access to the inner chitobiose at the trimmed-core CTBS rate. Water buffered."


intact = cell.stock(lysosome, "free_man3glcnac4_two_arms", U)
parts: tuple[Component, ...] = (
    TwoArmCoreCleavage(enzyme=active, intact=intact, trimmed=two, sugar=lumen),
)
start: dict[Stock, Quantity] = {intact: 0 * U}
