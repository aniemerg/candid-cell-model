"""R-HSA-3662318. HAT-B acts before the existing H4 deposition step.

PMID 11585814, human HAT-B peptide specificity and the K5/K12
deposition pattern. Select soluble NAA40-processed H4 as a cohort,
without claiming a prerequisite for HAT1 activity. Assume K12 first
and equal transfer coefficients. Use active cytosolic HAT1:RBBP7 sets
distinct from the free nuclear RBBP7 pulse. No second H4 synthesis.

Allow deposition at either stage. Sum the two transfer extents for
acetyl-CoA consumed, and both delivery extents for new K20me0 sites
from this branch. The pre-existing direct deposition route competes
for the same chain. K5 and K12 labels cease to be resolved on delivery,
keeping these chains outside the original four-unit H4 tail cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_naa50 import SolubleH4Acetylation
from runs.contributions.l07_naa40 import modified, k20, donor, coa
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Hat1Transfer(SolubleH4Acetylation):
    source = "Assume 0.3/(U² T) per transfer as for other soluble H4 acetylation."


class Hat1Delivery(Component):
    source = "Borrow the NAA40 handoff rate at both stages. Assume matched deposition capacity."
    cargo: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    handoff = parameter(1 / T, nonnegative=True)
    deliver = flow(source=cargo, target=site, rate=handoff * cargo, publish_total=True)


active = cell.stock(cytosol, "active_hat1_rbbp7", U)
mono = cell.stock(cytosol, "new_nac_h4_k12ac", U)
double = cell.stock(cytosol, "new_nac_h4_k12ac_k5ac", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0.05 * U / T, source="Assume effective HAT-B arrival as for NAA40."),
    degradation(active, 0.05 / T, source="Assume 20 T active lifetime as for NAA40."),
)
for name, substrate, product in (("hat1_k12", modified, mono), ("hat1_k5", mono, double)):
    parts += (
        Hat1Transfer(enzyme=active, acceptor=substrate, modified=product, donor=donor, released=coa).named(name),
        Hat1Delivery(cargo=product, site=k20).named(name + "_deposit"),
        RemodelerAccess(pool=product).named(name + "_access"),
        degradation(product, 0.1 / T, source="Retain free H4 10 T mean lifetime."),
    )
start: dict[Stock, Quantity] = {active: 1 * U, mono: 0 * U, double: 0 * U}
