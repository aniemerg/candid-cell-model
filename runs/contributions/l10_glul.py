"""Human-GEM MAR03890, P15104 RHEA:16170. Follow a GLUL-positive
cytosol. Glutamate released by amidotransferases consumes ATP and
one ammonium equivalent from the common deamination pool. Glutamine
rejoins SNAT1 delivery and can return its amide N to CAD, CTPS or
ASNS. Buffer metal and proton exchange, no matrix nitrogen transfer.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NitrogenCapture(Component):
    source = (
        "Listrom et al., PMC1218900, recombinant human enzyme with ammonia. "
        "Apparent Km glutamate 3.0 mM, ATP 2.0 mM, ammonia 0.15 mM. "
        "Use independent saturations at assumed 1 mM/U and 1/T maximum "
        "per mature active site. Hold protein turnover constant."
    )
    sites: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * sites * glu / (3 * U + glu) * atp / (2 * U + atp)
    ligate = cycle(rate=_capacity * nitrogen / (0.15 * U + nitrogen),
                   per_cycle=[move(1, glu, gln), spend(1, nitrogen),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_glul_sites", U)
reaction = NitrogenCapture(sites=active, glu=glutamate, nitrogen=ammonium, gln=glutamine,
                           atp=atp_c, adp=adp_c, pi=phosphate_c)
# Newly supplied GLUL must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_glul
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as glul_location
from runs.nuclear_inventory import cell as glul_inventory
from runs.contributions.l09_turnover import Access as glul_access
glul_unloaded = glul_inventory.stock(glul_location, "glul_unloaded", U)
glul_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    reaction,
    synthesis(glul_unloaded, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(glul_unloaded, glul_retirement, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
start[glul_unloaded] = 0 * U
parts = (*parts,
    glul_access(pool=glul_unloaded).named("bl_glul_unloaded_access"),
    glul_access(pool=active).named("bl_glul_competent_access"),
)
