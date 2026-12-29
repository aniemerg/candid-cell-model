"""O00299 RHEA:24424. Soluble CLIC1 activity, PMID 25581026.

Neither the HEDS Km (0.2738 mM, PMID 37759794) nor the selenite
Km (4.81 µM) measures dehydroascorbate affinity. Use illustrative
amount kinetics. Distinguish cytosolic input from oxidized vitamin
inside DBH granules. Product joins SVCT1-delivered vitamin and GSSG
reduction draws on cytosolic NADPH. No chloride transport assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l11_svct1 import inside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleClic1(Component):
    source = (
        "Use two GSH per reduction and linear effective thiol dependence "
        "for sequential chemistry. Assume 0.5/T oxidized vitamin removal "
        "at unit inputs, mobilizing 1 U GSH per T. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    regenerate = cycle(
        rate=activity * enzyme * oxidized * thiol,
        per_cycle=[move(1, oxidized, reduced), spend(2, thiol), form(1, disulfide)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "soluble_active_clic1", U)
# The cytosolic dehydroascorbate declared here is reduced by CLIC1
# below, by GSTO2 and the glutaredoxin route, moved into the ER by
# GLUT10, and carried back out by the GLUT1 leg of l09_glut1_dha and
# the GLUT3 leg of l08b_glut3_dha. It had no allocation policy; its
# one policy belongs here, with the declaration.
dha = cell.stock(cytosol, "dehydroascorbate", U)
parts: tuple[Component, ...] = (
    Access(pool=dha).named("cytosolic_dehydroascorbate_access"),
    SolubleClic1(enzyme=active, oxidized=dha, reduced=inside, thiol=gsh, disulfide=gssg),
    synthesis(active, 0.025 * U / T, source="Match cytosolic GSR illustrative supply."),
    degradation(active, 0.1 / T, source="Borrow GSR mean 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, dha: 0 * U}
