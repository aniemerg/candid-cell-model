"""PMID 20858431. PAK3 phosphorylation at two major sites lowers
Ca-calmodulin affinity of a chicken caldesmon fragment in vitro.
Transfer the direction to accessible human CALD1 in a conditional
cytosolic pulse. Leave minor sites and motor inhibition unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_pak3 import active
from runs.contributions.l02_msra import repaired
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaldesmonContact(Component):
    source = (
        "Borrow l01_mylk2 repaired CaM cohort, four-calcium loading, "
        "unit-input association and 2 T residence. Assume twofold "
        "faster release when doubly phosphorylated."
    )
    client: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * client * cam * ca,
                 per_cycle=[move(1, client, bound), spend(1, cam), spend(4, ca)])
    detach = cycle(rate=off * bound,
                   per_cycle=[move(1, bound, client), form(1, cam), form(4, ca)])


class CaldesmonTransfer(Component):
    source = (
        "Assume two rapid successive transfers to free CALD1 in 2 T "
        "at unit kinase and ATP. Ignore reset during this pulse."
    )
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(client, capacity=limit * client, grant=proportional)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    modify = cycle(rate=activity * kinase * client * atp,
                   per_cycle=[move(1, client, marked), move(2, atp, adp)], publish_extent=True)


plain, marked, bound, occupied = (
    cell.stock(cytosol, name, U) for name in (
        "accessible_cald1", "diphospho_cald1", "cald1_cam_ca4", "diphospho_cald1_cam_ca4",
    )
)
parts: tuple[Component, ...] = (
    CaldesmonTransfer(kinase=active, client=plain, marked=marked, atp=atp_c, adp=adp_c),
    CaldesmonContact(client=plain, cam=repaired, ca=calcium, bound=bound),
    CaldesmonContact(client=marked, cam=repaired, ca=calcium, bound=occupied,
                     off=1 / T).named("phosphocaldesmon_contact"),
)
# Vary PAK3 at fixed CALD1 and follow free Ca. Count four Ca and one
# repaired CaM in each complex and two phosphates in marked and occupied.
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, marked, bound, occupied)}
