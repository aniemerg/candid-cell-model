"""CPX-1756 P39059(3). PMID 20040604 reports recombinant human
trimer binding to the FN45 collagen-binding region in solid-phase
assays. Use the existing secreted type XV trimer and one accessible
fibronectin equivalent per contact. Assume transient exclusion from
restin release and mobile FN processing during local retention.

At matched ER trimer output compare restin and MMP14 fragment
production across FN availability. Count three intact alpha chains
and one FN in each retained unit. GAG site counts are unaffected.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_restin import intact, FibulinContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibronectinCapture(FibulinContact):
    source = "Borrow matrix encounter 1/(U T) and 4 T residence from the restin route."


retained = cell.stock(cytosol, "intact_col15a1_fibronectin", U)
parts: tuple[Component, ...] = (
    Access(pool=intact).named("intact_col15a1_access"),
    FibronectinCapture(core=intact, partner=free, bound=retained).named("col15_fn_fibronectincapture"),
)
start: dict[Stock, Quantity] = {retained: 0 * U}
