"""ER-facing terminal cholesterol synthesis via 7-dehydrocholesterol.

O75845 GO:0050046, rows 74362-5. Resolve two cytochrome b5 electron
equivalents, not the unrelated ergosterol reaction. Assume permissive
oxygen and buffered water and protons. Single reduced carrier pulse
without recharging. Human DHCR7 Q9UBM7 (PMID 9465114) supports
reduction of 7-DHC to cholesterol. Exclude the desmosterol branch.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SterolCompletion(Component):
    source = (
        "Assume first electron delivery controls desaturation and the "
        "second follows rapidly. Set each initial rate to 1 U/T at unit "
        "reactants and 2 U reduced cytochrome b5. No feedback inferred."
    )
    sc5d: Stock = reads_amount(U)
    dhcr7: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    desaturation = parameter(0.5 / (U * U * T), nonnegative=True)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    desaturate = cycle(
        rate=desaturation * sc5d * substrate * reduced,
        per_cycle=[spend(1, substrate), spend(2, reduced), form(1, intermediate), form(2, oxidized)],
    )
    finish = cycle(
        rate=reduction * dhcr7 * intermediate * donor,
        per_cycle=[spend(1, intermediate), spend(1, donor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


sc5d, dhcr7, lathosterol, dhc, cholesterol, reduced, oxidized = (
    cell.stock(cytosol, "er_" + name, U)
    for name in ("sc5d", "dhcr7", "lathosterol", "7dhc", "cholesterol", "b5_reduced", "b5_oxidized")
)
route = SterolCompletion(sc5d=sc5d, dhcr7=dhcr7, substrate=lathosterol, intermediate=dhc,
                         product=cholesterol, reduced=reduced, oxidized=oxidized, donor=nadph, spent=nadp)
# SOAT1 in l01_soat1, SOAT2 in l08b_soat2, sulfation and the sterol
# transfer routes all spend the accessible cholesterol declared here,
# and NPC1L1 fills it. It carried no allocation policy, so those
# simultaneous draws were unbounded; its one policy belongs here.
parts: tuple[Component, ...] = (route, Access(pool=cholesterol).named(
    "er_accessible_cholesterol_access"),) + tuple(
    part for stock in (sc5d, dhcr7)
    for part in (synthesis(stock, 0.1 * U / T, source="Assumed steady delivery at 1 U."),
                 degradation(stock, 0.1 / T, source="Assume 10 T mean active lifetime."))
)
start: dict[Stock, Quantity] = {
    sc5d: 1 * U, dhcr7: 1 * U, lathosterol: 0 * U, dhc: 0 * U,
    cholesterol: 0 * U, reduced: 2 * U, oxidized: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_dhcr7 = measured_lifetime("DHCR7", dhcr7)
parts = life_dhcr7.renew(parts)
start.update(life_dhcr7.start)
