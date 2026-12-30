"""Q96MI9 RHEA:60004. PMID 19152315 supports mammalian TTLL7
extension on polymerized beta tubulin. PMC4294487 reports CCP4
activity on short Glu chains. Assume accessibility of this particular
two-Glu branch to human CCP4, buffered water and zinc repletion.
Leave the branch point intact for CCP5. Compare VGLUT1 loading and
ATP use at fixed TTLL7 with and without CCP4. Count diglu once as
a neighboring TTLL6 stimulus and twice as incorporated glutamate.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_ttll7 import BetaTubulinInitiation, enzyme, marked, glutamate
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ccp5 import BranchRemoval
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class BetaExtension(BetaTubulinInitiation):
    # Inherit the ligation balance, with bare denoting the mono-Glu acceptor.
    source = "Assume half the initiation rate at matched inputs and 2/T access shared with CCP5."
    acceptor: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=limit * acceptor, grant=proportional)


class BetaShortening(BranchRemoval):
    source = "Reuse CCP5 hydrolysis balance for terminal Glu. Assume 0.5/T at 1 U CCP4 as for CCP3."


diglu = cell.stock(cytosol, "beta_tubulin_branch_diglu", U)
active = cell.stock(cytosol, "active_agbl1", U)
# Newly supplied AGBL1 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_agbl1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as agbl1_location
from runs.nuclear_inventory import cell as agbl1_inventory
from runs.contributions.l09_turnover import Access as agbl1_access
agbl1_unloaded = agbl1_inventory.stock(agbl1_location, "agbl1_unloaded", U)
agbl1_retirement = 0.05 / T

# AGBL1 (UniProt Q96MI9, RHEA:60004) supplies the cytosol pool read by BetaShortening.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "AGBL1", agbl1_unloaded, 0.05 * U / T,
    source='Illustrative unit steady CCP4 supply.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    BetaExtension(enzyme=enzyme, bare=marked, acceptor=marked, marked=diglu, glu=glutamate,
                  atp=atp_c, adp=adp_c, pi=phosphate_c, ligation=0.5 / (U * U * U * T)),
    BetaShortening(enzyme=active, branch=diglu, acceptor=marked, glu=glutamate,
                   activity=0.5 / (U * T)),
    *expression_birth.parts,
    degradation(agbl1_unloaded, agbl1_retirement, source="Borrow CCP5 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, diglu: 0 * U}
start.update(expression_birth.start)
start[agbl1_unloaded] = 0 * U
parts = (*parts,
    agbl1_access(pool=agbl1_unloaded).named("bl_agbl1_unloaded_access"),
    agbl1_access(pool=active).named("bl_agbl1_competent_access"),
)
