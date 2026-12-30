"""At low ammonium and high glucosamine 6-P, increasing GNPDA2
competes with GNPNAT1. When fructose 6-P and ammonium are abundant
the reverse request can instead supplement GFPT1. Both directions
conserve hexose phosphate and one nitrogen. Assume rapid anomer
exchange and buffered water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l06_amdhd2 import glcn6
from runs.contributions.l10_fbp2 import f6p
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HexosamineExchange(Component):
    source = (
        "Q8TDQ7 RHEA:12172. PMID 26887390 supports net return to "
        "F6P in keratinocytes for combined GNPDA activity. Assume "
        "unit saturation scales, common occupancy and equal limiting "
        "rates as a reversible sensitivity case. Equilibrium unknown. "
        "Do not transfer GNPDA1 allostery. Niu PMID 35579278 EV2 "
        "Tab3 median 89400 hepatocyte copies/cell cannot establish "
        "keratinocyte active sites in U."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    forward = parameter(1 / T, nonnegative=True)
    reverse = parameter(1 / T, nonnegative=True)
    _pair = sugar * nitrogen / (1 * U)
    _fraction = enzyme / (1 * U + amino + sugar + nitrogen + _pair)
    deaminate = cycle(rate=forward * _fraction * amino,
                      per_cycle=[move(1, amino, sugar), form(1, nitrogen)], publish_extent=True)
    aminate = cycle(rate=reverse * _fraction * _pair,
                    per_cycle=[move(1, sugar, amino), spend(1, nitrogen)], publish_extent=True)


active = cell.stock(cytosol, "active_gnpda2_sites", U)
route = HexosamineExchange(enzyme=active, amino=glcn6, sugar=f6p, nitrogen=ammonium)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional GNPDA2 cohort only."),
    degradation(active, 0.1 / T, source="Borrow GNPDA1 illustrative lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# GNPDA2 (UniProt Q8TDQ7, RHEA:12172) supplies the cytosol pool read by HexosamineExchange.
# Assume effective cytosolic competence at chain release. Direct one chain to the free pool
# before assembly of 6 copies. Only the assembled pool supplies activity.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GNPDA2", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
