"""P34969, PMIDs 33199589 and 35714614. Model inactive HTR7:Gs
separately from the productive serotonin ternary complex. At equal
receptor and ligand, vary preassociation and follow HTR4 exchange
and cyclase. Count Gs-GDP in resting and ternary, one serotonin in
bound and ternary, and one receptor in each of the four states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_htr4 as shared
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Htr7Exchange(Component):
    source = (
        "Borrow HTR4 ligand binding at 1/T with 3 U serotonin and "
        "2 T residence. Assume rapid release of intact GDP trimer "
        "on agonist capture, then renewed Gs engagement at 1/(U T) "
        "before exchange. Set both complex lifetimes to 2 T absent "
        "other exits. Ignore basal activity in this conditional pulse."
    )
    free: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    gs: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    preload = parameter(1 / (U * T), nonnegative=True)
    capture = parameter((1 / 3) / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    load = parameter(1 / (U * T), nonnegative=True)
    hold = cycle(rate=preload * free * gs, per_cycle=[move(1, free, resting), spend(1, gs)])
    release = cycle(rate=off * resting, per_cycle=[move(1, resting, free), form(1, gs)])
    displace = cycle(rate=capture * resting * ligand,
                     per_cycle=[move(1, resting, bound), spend(1, ligand), form(1, gs)])
    bind = cycle(rate=capture * free * ligand, per_cycle=[move(1, free, bound), spend(1, ligand)])
    unbind = cycle(rate=off * bound, per_cycle=[move(1, bound, free), form(1, ligand)])
    engage = cycle(rate=recruit * bound * gs, per_cycle=[move(1, bound, ternary), spend(1, gs)])
    escape = cycle(rate=off * ternary, per_cycle=[move(1, ternary, bound), form(1, gs)])
    exchange = cycle(rate=load * ternary * donor,
                     per_cycle=[move(1, ternary, bound), move(1, donor, displaced),
                                form(1, alpha), form(1, partner)], publish_extent=True)


free, resting, bound, ternary = states = tuple(
    cell.stock(cytosol, "htr7_" + name, U) for name in
    ("surface", "inactive_gs", "serotonin", "serotonin_gs")
)
parts: tuple[Component, ...] = (
    Htr7Exchange(free=free, resting=resting, ligand=shared.agonist, bound=bound,
                 ternary=ternary, gs=shared.trimer, alpha=shared.active, partner=shared.partner,
                 donor=shared.gtp, displaced=shared.gdp),
    *(Access(pool=s).named(f"htr7_access_{i}") for i, s in enumerate(states)),
    synthesis(free, 0 * U / T, source="Conditional HTR7 surface supply."),
    degradation(free, 0.05 / T, source="Assume free receptor lifetime ten ligand residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
