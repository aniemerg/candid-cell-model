"""Basal heart-type PFKFB2 competes with PFKFB4 for both sugar forms.

O60825, RHEA:17289 and PMID 11069105. Use annotated baseline apparent
Km 57 µM fructose 6-phosphate for kinase and 5.1 µM fructose 2,6-
bisphosphate for phosphatase. Exclude PKB and AMPK treatment values.
Assume the accessible beta-D pools each correspond to 100 µM/U.
Compare PFKL supply with a PFKFB2 pulse at equal PFKFB4. The total
sugar contribution is conserved even while ATP becomes ADP and Pi.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pfkfb4 import f26bp, f6p, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasalHeartPfk(Component):
    source = (
        "Count competent sites in assembled bifunctional enzyme. Borrow "
        "PFKFB4 unit maximal kinase and 1 U ATP saturation scale. Assume "
        "equal maximum capacities as a neutral baseline, without applying "
        "the PFKFB4 activity ratio. Buffer water and protons."
    )
    active: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half_sugar = parameter(0.57 * U)
    half_regulator = parameter(0.051 * U)
    kinase = parameter(1 / T, nonnegative=True)
    phosphatase = parameter(1 / T, nonnegative=True)
    make = cycle(
        rate=kinase * active * sugar / (sugar + half_sugar) * atp / (atp + 1 * U),
        per_cycle=[move(1, sugar, regulator), move(1, atp, adp)], publish_extent=True,
    )
    remove = cycle(
        rate=phosphatase * active * regulator / (regulator + half_regulator),
        per_cycle=[move(1, regulator, sugar), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "basal_pfkfb2_sites", U)
route = BasalHeartPfk(active=active, sugar=f6p, regulator=f26bp, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=f26bp).named("f26bp_access"),
    synthesis(active, 0 * U / T, source="Optional heart-type cohort only."),
    degradation(active, 0.05 / T, source="Borrow PFKFB4 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
