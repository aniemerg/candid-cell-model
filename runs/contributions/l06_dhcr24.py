"""Human-GEM 2.2.0 MAR01535 (CC BY 4.0), RHEA:33920, Q15392.
Compare TM7SF2 triene input with and without early DHCR24 activity.
The alternative C30 route releases C29 dihydro-FF-MAS and C1 formate
after three further NADPH. Distinguish both C29 pools from cholesterol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_lss import cyp, formate, lanosterol, nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EarlyReduction(Component):
    source = (
        "PMC6269928. Early ER side-chain reduction is optional. "
        "Later sterols may be preferred. Assume active flavin-loaded "
        "DHCR24 and 1/(U² T) dilute turnover matched to CYP51A1 "
        "for comparison only. Buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * substrate * donor,
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


class Demethylation(Component):
    source = (
        "PMID 9559662 human CYP51 accepts dihydrolanosterol. Match "
        "l05_lss stepwise 1 T oxidation at unit pools, shared CYP51A1 "
        "and POR with low occupancy, buffered oxygen, protons and water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _scale = activity * enzyme * donor
    first = cycle(rate=_scale * substrate,
                  per_cycle=[move(1, substrate, alcohol), move(1, donor, spent)])
    second = cycle(rate=_scale * alcohol,
                   per_cycle=[move(1, alcohol, aldehyde), move(1, donor, spent)])
    release = cycle(rate=_scale * aldehyde,
                    per_cycle=[move(1, aldehyde, product), move(1, donor, spent), form(1, carbon)],
                    publish_extent=True)


active, dihydro, alcohol, aldehyde, diene = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_active_dhcr24", "dihydrolanosterol", "hydroxymethyl_dihydrolanosterol",
        "formyl_dihydrolanosterol", "dihydro_ff_mas",
    )
)
parts: tuple[Component, ...] = (
    EarlyReduction(enzyme=active, substrate=lanosterol, product=dihydro, donor=nadph, spent=nadp),
    Demethylation(enzyme=cyp, substrate=dihydro, alcohol=alcohol, aldehyde=aldehyde,
                  product=diene, carbon=formate, donor=nadph, spent=nadp),
    Access(pool=lanosterol).named("er_lanosterol_access"),
    synthesis(active, 0 * U / T, source="Optional mature ER DHCR24 pulse."),
    degradation(active, 0.05 / T, source="Assume 20 T residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
