"""Compare matched DIPP3alpha and beta cohorts in the same IP7 pulse.

Hold summed DIPP3 amount fixed and vary the beta fraction. Follow
PPIP5K2 substrate use and IP6K recycling. Each hydrolysis yields IP6
and one free phosphate. PRPP competes at the same sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nudt4 import ip6, ip7
from runs.contributions.l12_nampt import prpp
from runs.contributions.met_ribose15 import r15bp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class DippThreeBeta(Component):
    source = (
        "Q96G61 PMID 12105228 DIPP3beta Km 0.053 micromolar 5-IP7 "
        "at pH 7.2 and 37 C. Use l10_nudt10 scale 0.1 micromolar/U. "
        "Represent roughly twofold higher in vitro activity as a "
        "twofold maximum versus DIPP3alpha, an assumed interpretation. "
        "PMID 12121577 gives 4 micromolar, a distinct 40 U alternative."
    )
    enzyme: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    km = parameter(0.53 * U, within=(0.001, 1000))
    turnover = parameter(0.1 / T, nonnegative=True)
    # Q96G61, RHEA:80811, PMID 12370170. Choose this alternative
    # human hydrolase. Assume PRPP and IP7 share a catalytic population.
    # A lower apparent PRPP midpoint weakens competition by IP7. The
    # turnover ratio and midpoint in U are assumed. Buffer water and H+.
    # Follow l01_rbks in assuming rapid PRPP exchange across nuclear pores.
    # Each event leaves one phosphate on C1, another on C5 and one free Pi.
    activated_ribose: Stock = reads_amount(U)
    ribose_bisphosphate: Stock = reads_amount(U)
    prpp_half = parameter(0.25 * U, within=(0.001, 1000))
    relative = parameter(0.1, within=(0, 1))
    _load = 1 + seven / km + activated_ribose / prpp_half
    _free = turnover * enzyme / _load
    consume_prpp = cycle(
        rate=_free * relative * activated_ribose / prpp_half,
        per_cycle=[move(1, activated_ribose, ribose_bisphosphate), form(1, pi)],
        publish_extent=True,
    )
    hydrolyze = cycle(rate=_free * seven / km,
                      per_cycle=[move(1, seven, six), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_nudt11", U)
reaction = DippThreeBeta(
    enzyme=active, seven=ip7, six=ip6, pi=phosphate_c,
    activated_ribose=prpp, ribose_bisphosphate=r15bp,
)
# Newly supplied NUDT11 must acquire Mn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_nudt11
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as nudt11_location
from runs.nuclear_inventory import cell as nudt11_inventory
from runs.contributions.l09_turnover import Access as nudt11_access
nudt11_unloaded = nudt11_inventory.stock(nudt11_location, "nudt11_unloaded", U)
nudt11_retirement = 0.05 / T

# NUDT11 (UniProt Q96G61, GO:0008486) supplies the cytosol pool read by DippThreeBeta.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "NUDT11", nudt11_unloaded, 0 * U / T,
    source='Conditional DIPP3beta cohort.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(nudt11_unloaded, nudt11_retirement, source="Match DIPP3alpha 20 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)
start[nudt11_unloaded] = 0 * U
parts = (*parts,
    nudt11_access(pool=nudt11_unloaded).named("bl_nudt11_unloaded_access"),
    nudt11_access(pool=active).named("bl_nudt11_competent_access"),
)
