"""An optional DIPP3alpha pulse competes with PPIP5K2.

At fixed IP6K delivery compare 1,5-IP8 and XPR1 export across NUDT10
amounts. Each hydrolysis releases one phosphate and leaves the inositol
core available for ATP-dependent regeneration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nudt4 import ip6, ip7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class DippThreeAlpha(Component):
    source = (
        "Q8NFP7 PMID 12105228 human DIPP3alpha, 5-PP-InsP5 Km "
        "0.088 micromolar at pH 7.2 and 37 C. Use l12_ip6k2 scale "
        "0.1 micromolar/U. Keep 1.3 micromolar (PMID 12121577) as "
        "a separate 13 U sensitivity case. Borrow DIPP2 turnover "
        "0.05/T under buffered metal and water. Omit other substrates."
    )
    enzyme: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    km = parameter(0.88 * U, within=(0.001, 1000))
    turnover = parameter(0.05 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * seven / (km + seven),
                      per_cycle=[move(1, seven, six), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_nudt10", U)
reaction = DippThreeAlpha(enzyme=active, seven=ip7, six=ip6, pi=phosphate_c)
# Newly supplied NUDT10 must acquire Mn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_nudt10
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as nudt10_location
from runs.nuclear_inventory import cell as nudt10_inventory
from runs.contributions.l09_turnover import Access as nudt10_access
nudt10_unloaded = nudt10_inventory.stock(nudt10_location, "nudt10_unloaded", U)
nudt10_retirement = 0.05 / T

# NUDT10 (UniProt Q8NFP7, GO:0008486) supplies the cytosol pool read by DippThreeAlpha.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "NUDT10", nudt10_unloaded, 0 * U / T,
    source='Optional expression given tissue-biased abundance.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(nudt10_unloaded, nudt10_retirement, source="Assume mean active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l10_nudt10_active_access"),
)
start[nudt10_unloaded] = 0 * U
parts = (*parts,
    nudt10_access(pool=nudt10_unloaded).named("bl_nudt10_unloaded_access"),
)
