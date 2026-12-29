"""Optional epithelial boundary sites and ZO-1, indexed from cytosol.

Q07157 376227 (IDA junction localization) and 376195 (IMP assembly
regulation). Dev Cell S1534580720305979, isolated actin-binding regions
gave Kd around 10 micromolar for F-actin. Use only the weak-binding
regime: arbitrary U have no molar calibration. Track one occupied ACTB
equivalent per link, transiently unavailable to other filament readers.
No filament severing or inference about whole filament lengths.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionalLink(Component):
    source = (
        "Assume scaffold docking precedes actin linkage, and dissociation "
        "occurs in reverse order. At 1 U polymer the assumed link off rate "
        "is four times the association rate. Docking scale from l02_polarity."
    )
    mobile: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    association = parameter(0.25 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=recruitment * mobile * sites,
                 per_cycle=[spend(1, mobile), spend(1, sites), form(1, docked)])
    leave = cycle(rate=departure * docked,
                  per_cycle=[spend(1, docked), form(1, sites), form(1, mobile)])
    link = cycle(rate=association * polymer * docked,
                 per_cycle=[spend(1, polymer), spend(1, docked), form(1, linked)])
    unlink = cycle(rate=dissociation * linked,
                   per_cycle=[spend(1, linked), form(1, polymer), form(1, docked)])


mobile, sites, docked, linked = (
    cell.stock(cytosol, "tjp1_" + name, U)
    for name in ("mobile", "free_junction_sites", "docked", "actb_link")
)
partition = JunctionalLink(mobile=mobile, sites=sites, docked=docked, polymer=filament, linked=linked)
# l02_tjp1_nhs holds NHS-A on the docked form, a second consumer. Mobile
# ZO-1 is now drawn by junction docking and by the loss that came with the
# RUNX1-driven gene in l04b_tjp1_runx1, so its one policy sits here with
# the declaration.
parts: tuple[Component, ...] = (partition,
                               Access(pool=docked).named("tjp1_docked_access"),
                               Access(pool=mobile).named("tjp1_mobile_access"))
# Fixed 1 U mobile cohort awaits supplied sites. Unknown background excluded.
start: dict[Stock, Quantity] = {mobile: 1 * U, sites: 0 * U, docked: 0 * U, linked: 0 * U}
