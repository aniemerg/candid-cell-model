"""Return trimethyl-capped U1 through the shared transport machinery.

R-HSA-191830, PMID 19339969. Count one SNUPN and KPNB1 per U1.
Since SMN is returned by the existing Sm assembly step, assume one
free complex reassociates for import. Return it via the existing
nuclear STRAP reserve. Pool nuclear arrival and Ran-GTP loading of
KPNB1. Do not infer Ran dependence of the pore crossing itself.
Use a second Ran-GTP with XPO1 for SNUPN export. Pore stripping
hands XPO1:Ran to the existing hydrolysis route.

At matched trimethyl U1 and carrier pulses vary KPNB1. Follow free U1
for recruitment, XPO1 access by PHAX and carrier reuse. Count loaded
in KPNB1, U1 and SMN. Count bound, loaded, inside and returning with
free SNUPN. Include returning in XPO1 and Ran inventories.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_u1_tgs1 as cap, l08_cby1 as pore, l08_kpna1 as imp
from runs.contributions.l01_smn import smn
from runs.contributions.l04_strap import reserve
from runs.contributions.l04_u1 import free_u1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SnurportinTransport(Component):
    source = (
        "R-HSA-191830. Borrow KPNA1 capture and release rates and "
        "CRM1 cargo transit and stripping. All are assumed unit scales."
    )
    cargo: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    smn: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * cargo * beta * smn,
                 per_cycle=[move(1, cargo, loaded), spend(1, beta), spend(1, smn)])
    enter = cycle(
        rate=release * loaded * ran,
        per_cycle=[move(1, loaded, delivered), move(1, ran, complexed), form(1, reserve), form(1, inside)],
        publish_extent=True,
    )
    export = cycle(rate=pore.route.transit * inside * receptor * ran,
                   per_cycle=[move(1, inside, returning), spend(1, receptor), spend(1, ran)])
    strip = cycle(rate=pore.route.stripping * ranbp2 * returning,
                  per_cycle=[move(1, returning, free), form(1, stripped)], publish_extent=True)


loaded = cell.stock(cytosol, "kpnb1_snupn_smn_u1", U)
inside = cell.stock(nucleus, "free_snupn", U)
returning = cell.stock(cytosol, "xpo1_ran_snupn", U)
route = SnurportinTransport(cargo=cap.bound, beta=imp.target, smn=smn, loaded=loaded,
                            ran=pore.ran_gtp, complexed=imp.complexed, reserve=reserve,
                            delivered=free_u1, inside=inside, receptor=pore.xpo1,
                            returning=returning, ranbp2=pore.ranbp2, stripped=pore.stripped,
                            free=cap.carrier)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {loaded: 0 * U, inside: 0 * U, returning: 0 * U}
