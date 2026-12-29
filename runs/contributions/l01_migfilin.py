"""A finite migfilin pulse can recruit filamin to kindlin-positive sites.

Compare beta1 tail return to ICAP-1 with matched kindlin, filament and
migfilin and with or without available filamin. Include recruited and
bridged states in beta1, kindlin and migfilin totals, and count a single
filamin site in the latter. Filament encounter follows l12_kindlin
without assigning another ACTB unit to an existing polymer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kindlin import bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MigfilinRecruitment(Component):
    source = (
        "R-HSA-430341, PMID 12679033. Mig-2 is kindlin-2. Distinct "
        "migfilin regions contact kindlin and filamin. Assume recruitment "
        "before direct actin engagement in this subset, with dissociation "
        "in reverse order. Lump filamin attachment to accessible F-actin "
        "and bridge capture. Borrow l12_kindlin unit encounter rates and "
        "2 T actin residence. Closed adaptor pulse without replacement."
    )
    adhesion: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    crosslinker: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(recruited, capacity=ceiling * recruited, grant=proportional)
    recruit = cycle(rate=encounter * adhesion * adaptor,
                    per_cycle=[spend(1, adhesion), spend(1, adaptor), form(1, recruited)])
    leave = cycle(rate=off * recruited,
                  per_cycle=[spend(1, recruited), form(1, adhesion), form(1, adaptor)])
    tether = cycle(rate=capture * recruited * crosslinker * polymer,
                   per_cycle=[spend(1, recruited), spend(1, crosslinker), form(1, bridge)],
                   publish_extent=True)
    detach = cycle(rate=release * bridge,
                   per_cycle=[spend(1, bridge), form(1, recruited), form(1, crosslinker)])


migfilin = cell.stock(cytosol, "free_migfilin", U)
recruited = cell.stock(cytosol, "beta1_kindlin2_migfilin", U)
filamin = cell.stock(cytosol, "migfilin_accessible_filamin_sites", U)
bridged = cell.stock(cytosol, "beta1_kindlin2_migfilin_filamin", U)
route = MigfilinRecruitment(
    adhesion=bound, adaptor=migfilin, recruited=recruited,
    crosslinker=filamin, polymer=filament, bridge=bridged,
)
# The accessible filamin dimers are spent by the bridge here, by the
# two-actin crosslink of l01_flna and by FILIP1 in l02_filip1_flna.
# One policy for all three, with the declaration.
parts: tuple[Component, ...] = (
    route, Access(pool=filamin).named("migfilin_accessible_filamin_access"),
)
start: dict[Stock, Quantity] = {migfilin: 0 * U, recruited: 0 * U, filamin: 0 * U, bridged: 0 * U}
