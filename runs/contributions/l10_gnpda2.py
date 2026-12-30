"""At low ammonium and high glucosamine 6-P, increasing GNPDA2
competes with GNPNAT1. When fructose 6-P and ammonium are abundant
the reverse request can instead supplement GFPT1. Both directions
conserve hexose phosphate and one nitrogen. Assume rapid anomer
exchange and buffered water.

Q8TDQ7, PMID 12616532.
Use free GlcNAc6P from the cytosolic salvage pool. AMDHD2 removes
this effector while supplying glucosamine 6-phosphate. The direct
GNPDA2 annotation supports the sign. Do not borrow an affinity from
GNPDA1. Multiply the common enzyme term once so the zero-net-flux
ratio is unchanged.
Assume a linear weight, 1 U midpoint and up to 2-fold
activation over basal turnover. No subunit count follows from this
response shape.
Regulatory binding is rapid. Neglect sequestration of the signal.
The original enzyme inventory and reaction balances are retained.
"""
from runs.contributions.l09_hexb import phosphate as feedback_acetylated
from runs.oligomerization import homomer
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
        "Q8TDQ7, PMID 12616532. Assume rapid regulatory occupancy. "
        "Q8TDQ7 RHEA:12172. PMID 26887390 supports net return to "
        "F6P in keratinocytes for combined GNPDA activity. Assume "
        "unit saturation scales, common occupancy and equal limiting "
        "rates as a reversible sensitivity case. Equilibrium unknown. "
        "Use the GNPDA2 regulatory annotation. Niu PMID 35579278 EV2 "
        "Tab3 median 89400 hepatocyte copies/cell cannot establish "
        "keratinocyte active sites in U."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    acetylated: Stock = reads_amount(U)
    signal_half = parameter(1 * U, within=(0.0001, 1000))
    maximum_gain = parameter(2, within=(1, 100))
    _signal = acetylated / signal_half
    _weight = _signal
    _response = (1 + maximum_gain * _weight) / (1 + _weight)
    forward = parameter(1 / T, nonnegative=True)
    reverse = parameter(1 / T, nonnegative=True)
    _pair = sugar * nitrogen / (1 * U)
    _fraction = _response * enzyme / (1 * U + amino + sugar + nitrogen + _pair)
    deaminate = cycle(rate=forward * _fraction * amino,
                      per_cycle=[move(1, amino, sugar), form(1, nitrogen)], publish_extent=True)
    aminate = cycle(rate=reverse * _fraction * _pair,
                    per_cycle=[move(1, sugar, amino), spend(1, nitrogen)], publish_extent=True)


active = cell.stock(cytosol, "active_gnpda2_sites", U)
route = HexosamineExchange(
    acetylated=feedback_acetylated,
    enzyme=active,
    amino=glcn6,
    sugar=f6p,
    nitrogen=ammonium,
)
# GNPDA2 forms a 6-chain enzyme. Mature GNPDA2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
gnpda2_assembly = homomer(
    "GNPDA2", cytosol, active, ((1, 1, 2), (1, 2, 3), (3, 3, 6)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=2 / U, loss=0.05 / T,
    source=("UniProtKB Q8TDQ7 (GNPDA2), RHEA:12172, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(gnpda2_assembly.chain, 0 * U / T, source="Conditional GNPDA2 cohort only."),
    degradation(active, 0.1 / T, source="Borrow GNPDA1 illustrative lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# GNPDA2 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "GNPDA2", gnpda2_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *gnpda2_assembly.parts)
start.update(gnpda2_assembly.start)
