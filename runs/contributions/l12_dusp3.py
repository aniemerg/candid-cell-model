"""P51452 RHEA:10684. A competing nuclear ERK2 inactivation route.

PMID 10224087 identifies ERK2 as a VHR substrate and a nuclear
constitutive phosphatase. doi:10.1111/febs.12077 summarizes the
tyrosine preference in ERK. Resolve one phosphate per hydrolysis
and distinguish the remaining phosphothreonine intermediate from
fully reset ERK2. Compare DUSP1 turnover at equal nuclear input.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l12_dusp1 import marked, plain, phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SequentialReset(Component):
    source = (
        "Use a common saturating site with 1 U half-scale for either "
        "substrate. Match DUSP1's 0.5/T effective clearance at 1 U "
        "enzyme and 1 U doubly phosphorylated ERK2. Assume tenfold "
        "slower completion as a sensitivity parameter. Retain mono-"
        "phosphorylated material in the nucleus until completion and "
        "allow phosphate exchange with cytosol. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ratio = parameter(0.1, within=(0, 1))
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = turnover * enzyme / (half + double + single)
    remove_y = cycle(rate=_rate * double, per_cycle=[move(1, double, single), form(1, pi)],
                     publish_extent=True)
    remove_t = cycle(rate=ratio * _rate * single, per_cycle=[move(1, single, plain), form(1, pi)],
                     publish_extent=True)


enzyme = cell.stock(nucleus, "active_dusp3", U)
single = cell.stock(nucleus, "erk2_phosphothreonine_only", U)
route = SequentialReset(enzyme=enzyme, double=marked, single=single, plain=plain, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(enzyme, 0.025 * U / T, source="Assume 0.25 U constitutive nuclear pool."),
    degradation(enzyme, 0.1 / T, source="Borrow nuclear DUSP1 replacement scale."),
)
# Include single in ERK2 total and one phosphate per single in bound P.
start: dict[Stock, Quantity] = {enzyme: 0.25 * U, single: 0 * U}
