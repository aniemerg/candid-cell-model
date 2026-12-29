"""CPX-6030. How does late CCT8 supply affect early CCT7 use?

PMID 37625406 distinguishes labile late partners from early 2/4/5/7.
PMID 29449567 Data 2 row 753 reports whole CCT8 half-lives of 158.079
and 189.27 h in non-dividing human hepatocytes. These include stable
assembled copies and cannot set the free-subunit loss per model T.
Use free CCT3 and TCP1 2 T mean residence for this late chain.

Supply CCT7 by message instead of prepacked sets. At matched other
partners vary CCT8 message and follow shared free ribosomes, early
cores awaiting CCT8 and ACTB transfer. A translated CCT8 serves
either zeta branch. Balance completed translations against free loss,
free chains and one chain per extended or later ring equivalent.
Each completed double ring supplies two folding slots.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l01_cct5 import eight
from runs.contributions.l12_cct7 import ChainAllocation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


message = cell.stock(cytosol, "cct8_mrna", U)
inactive = cell.stock(cytosol, "cct8_inactive_mrna", U)
engaged = cell.stock(cytosol, "cct8_ribosomes", U)
supply = tr.Translation(message=message, free=tr.free, engaged=engaged, product=eight).named("translate_cct8")
parts: tuple[Component, ...] = (
    supply,
    tr.MessageDecay(message=message, inactive=inactive).named("cct8_decay"),
    ChainAllocation(free=eight).named("cct8_assembly_access"),
    degradation(eight, 0.5 / T, source=__doc__),
)
start: dict[Stock, Quantity] = {message: 0 * U, inactive: 0 * U, engaged: 0 * U}
