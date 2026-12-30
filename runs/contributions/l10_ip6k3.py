"""Compare an optional cytosolic IP6K3 cohort at low and high IP6.
Increased 5-IP7 delivery supports PPIP5K2 and DIPP hydrolysis while
competing with IP6K1/2. Conserve inositol rings and adenylates, adding
one terminal phosphate per turn. No inference of relative expression.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l10_nudt4 import ip6, ip7
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThirdInsP6Kinase(Component):
    source = (
        "Q96PC2 RHEA:12793 PMID 11502751. Tagged human IP6K3 Km "
        "0.9 micromolar for IP6 (PMID 24152294 Table 1). Use local "
        "0.1 micromolar/U from l12_ip6k2. Assume separable ATP "
        "response with midpoint 1 U, buffered Mg and 1/T per active "
        "enzyme at saturation. No conversion of assay minutes to T."
    )
    enzyme: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    km = parameter(9 * U, within=(0.001, 1000))
    midpoint = parameter(1 * U, within=(0.001, 1000))
    transfer = cycle(
        rate=maximum * enzyme * six / (six + km) * atp / (atp + midpoint),
        per_cycle=[move(1, six, seven), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_ip6k3", U)
route = ThirdInsP6Kinase(enzyme=active, six=ip6, seven=ip7, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional IP6K3 pulse only."),
    degradation(active, 0.1 / T, source="Borrow IP6K2 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# IP6K3 (UniProt Q96PC2, RHEA:12793) supplies the cytosol pool read by ThirdInsP6Kinase.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "IP6K3", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
