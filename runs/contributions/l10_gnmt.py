"""Human-GEM MAR03901. Folate feedback on the l08_gnmt hepatic pulse.

UniProt Q14749 assigns two 5-methyl-THF per tetramer by similarity.
Approximate as independent inhibitory pairs of catalytic sites within
intact tetramers. One bound folate removes two sites from SAM use and
SAH formation. MTHFR supplies this ligand and MTR consumes free ligand.
Count one folate and two sites per occupied pair, protected until release.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_mthfr import methyl
from runs.contributions.l08_gnmt import sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FolateFeedback(Component):
    source = (
        "PMC2576408 shows sensitivity to GNMT acetylation and folate chain "
        "length. Assume mature enzyme and pool folate forms. Choose 1 U "
        "free folate midpoint and 1 T dwell relative to 20 T free lifetime."
    )
    free: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * (free / 2) * ligand,
                 per_cycle=[spend(2, free), spend(1, ligand), form(1, pair)])
    unbind = cycle(rate=release * pair,
                   per_cycle=[spend(1, pair), form(2, free), form(1, ligand)])


bound = cell.stock(cytosol, "gnmt_methyl_thf_pair", U)
parts: tuple[Component, ...] = (
    FolateFeedback(free=sites, ligand=methyl, pair=bound),
    Access(pool=sites).named("free_gnmt_access"),
    Access(pool=methyl).named("methyl_thf_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
