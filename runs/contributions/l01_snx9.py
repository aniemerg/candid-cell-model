"""Optional pit-specific N-WASP pool links surface lipid and Arp2/3.

Compare EPN3 coating and existing branch-linked ACTB growth with and
without SNX9 at fixed lipid, filament and N-WASP. Count one PI(4,5)P2
in each membrane state. Count one N-WASP in the active state. This
pulse is distinct from implicit N-WASP in CDC42 and nephrin routes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import destinations, l01_arp
from runs.contributions.l01_wash import WashRecruitment
from runs.contributions.l05_bdkrb2 import pip2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PitRecruitment(Component):
    source = (
        "R-HSA-8868230. PMID 17609109 reports SNX9 association with "
        "N-WASP and stimulation of Arp2/3-dependent assembly. Assume "
        "one effective lipid site per SNX9 unit, permissive curvature, "
        "no additional PI(3,4)P2 requirement and reverse-order release. "
        "Borrow EPN3 1 T loading at unit inputs and 2 T residence, "
        "2/T membrane access. Stable protein cohorts during the pulse."
    )
    adaptor: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(docked, capacity=ceiling * docked, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * adaptor * lipid,
                 per_cycle=[move(1, adaptor, docked), spend(1, lipid)])
    leave = cycle(rate=off * docked,
                  per_cycle=[move(1, docked, adaptor), form(1, lipid)])
    bind = cycle(rate=recruit * docked * regulator,
                 per_cycle=[move(1, docked, active), spend(1, regulator)])
    release = cycle(rate=off * active,
                    per_cycle=[move(1, active, docked), form(1, regulator)])


class PitBranchRecruitment(WashRecruitment):
    source = "Assume SNX9-bound N-WASP recruits the same Arp2/3 pool at the WASH scale."


snx9 = cell.stock(cytosol, "pit_available_snx9", U)
docked = cell.stock(cytosol, "pip2_snx9", U)
wasl = cell.stock(cytosol, "pit_available_wasl", U)
active = cell.stock(cytosol, "pip2_snx9_wasl", U)
route = PitRecruitment(adaptor=snx9, lipid=pip2, docked=docked, regulator=wasl, active=active).named("snx9_pitrecruitment")
branch = PitBranchRecruitment(exposed=active, filament=destinations.filament, free=l01_arp.free, bound=l01_arp.bound)
parts: tuple[Component, ...] = (route, branch)
start: dict[Stock, Quantity] = {s: 0 * U for s in (snx9, docked, wasl, active)}
