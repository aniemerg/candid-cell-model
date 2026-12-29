"""Alternative H3K27 state and recruitment in the shared nuclear inventory.

The R03 packet annotations below motivate the activities. All values in U and
T, coexistence, common substrate access and reader competition are illustrative.
We count sites, not acetyl groups. Donor supply and products are outside scope.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.nuclear_inventory import acetylated, brd4_bound, cell, nucleus, nurd, unmarked


class Acetylation(Component):
    """SC01 SiteAccess shares unmarked sites across CREBBP and both PRC2 variants."""

    source = "Q92793 CREBBP, GO:0044017 IDA 587116. Assume nonlimiting acetyl-CoA."
    catalyst: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * T), nonnegative=True)
    acetylate = flow(
        source=available, target=product, rate=activity * catalyst * available,
        publish_total=True,
    )


class Deacetylation(Component):
    """Preassembled NuRD acts catalytically. No assembly stoichiometry assumed."""

    source = (
        "CPX-922 ComplexTab 290, description and GO:0004407 (ECO:0005547, inferred). "
        "H3K27ac as a substrate is a hypothesis."
    )
    catalyst: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * T), nonnegative=True)
    deacetylate = flow(
        source=substrate, target=recovered, rate=activity * catalyst * substrate,
        publish_total=True,
    )


class ReaderRecruitment(Component):
    """Acetylation signals recruitment without being spent or protected.

    A recruited reader reserves one synthetic docking slot until release.
    Slots are separate from histone sites. This allows lag after mark loss
    and makes no claim about direct occupancy or physical exclusion.
    """

    source = (
        "GO:0140119 IDA, O60885 BRD4 61063 and O95619 YEATS4 89878. "
        "Equal default rates are a symmetric control."
    )
    signal: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    docks: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(
        rate=association * free * docks * signal,
        per_cycle=[spend(1, free), spend(1, docks), form(1, recruited)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * recruited,
        per_cycle=[spend(1, recruited), form(1, docks), form(1, free)],
        publish_extent=True,
    )


class DockAccess(Component):
    source = "Synthetic limit on recruitment per available slot, split by demand."
    docks: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(docks, capacity=ceiling * docks, grant=proportional)


crebbp = cell.stock(nucleus, "crebbp", U)
brd4_free = cell.stock(nucleus, "brd4_free", U)
yeats4_free = cell.stock(nucleus, "yeats4_free", U)
yeats4_bound = cell.stock(nucleus, "yeats4_recruited", U)
free_ac_docks = cell.stock(nucleus, "free_ac_docks", U)

start: dict[Stock, Quantity] = {
    crebbp: 1 * U, brd4_free: 1 * U, yeats4_free: 1 * U, yeats4_bound: 0 * U,
    free_ac_docks: 1 * U,
}

write = Acetylation(catalyst=crebbp, available=unmarked, product=acetylated)
erase = Deacetylation(catalyst=nurd, substrate=acetylated, recovered=unmarked)
brd4 = ReaderRecruitment(
    signal=acetylated, free=brd4_free, docks=free_ac_docks, recruited=brd4_bound,
).named("brd4")
yeats4 = ReaderRecruitment(
    signal=acetylated, free=yeats4_free, docks=free_ac_docks, recruited=yeats4_bound,
).named("yeats4")
parts: tuple[Component, ...] = (write, erase, brd4, yeats4, DockAccess(docks=free_ac_docks))
