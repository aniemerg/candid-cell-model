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
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
