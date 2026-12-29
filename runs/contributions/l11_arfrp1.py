"""Optional ARFRP1-dependent capture of PHETA1 return carriers.

Add active ARFRP1 and recruitment-competent ARL1 with PHETA cargo.
Compare free TGN SNAREs and returned cargo with recruitment disabled.
Held counts one carrier, one ARL1 and one golgin site. Docked counts the
latter two only. Recycle both on fusion, leaving GARP available.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ap5 import ready, cis
from runs.contributions.l08_plekhj1 import inward, golgi
from runs.contributions.l11_arl5b import membrane
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolginCapture(Component):
    source = (
        "R-HSA-6814086. PMID 31575603 places ARFRP1 upstream of ARL1 "
        "and ARL5. Resolve the golgin arm and read existing GARP. Assume "
        "stable preloaded GTPases over one recruitment pulse, permissive "
        "ARL1 membrane insertion and one effective golgin-245 docking "
        "site per localized ARL1. Test PHETA cargo eligibility alongside "
        "its original route. Assume capture commits to GARP-assisted "
        "fusion. Borrow 1 T association, 2 T residence from ARL5B and "
        "AP5 pairing at unit GARP. Cap access at two unit binding hazards."
    )
    upstream: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    golgin: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(2 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    local_access = share(local, capacity=ceiling * local, grant=proportional)
    dock_access = share(docked, capacity=ceiling * docked, grant=proportional)
    traffic = share(cargo, capacity=ceiling * cargo, grant=proportional)
    recruit = flow(source=soluble, target=local, rate=recruitment * upstream * soluble)
    detach = flow(source=local, target=soluble, rate=release * local)
    dock = cycle(rate=association * local * golgin,
                 per_cycle=[move(1, local, docked), spend(1, golgin)])
    undock = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, local), form(1, golgin)])
    capture = cycle(rate=association * docked * cargo,
                    per_cycle=[move(1, docked, held), spend(1, cargo)])
    fuse = cycle(rate=pairing * garp * held * ready,
                 per_cycle=[move(1, held, docked), form(1, returned), move(1, ready, cis)],
                 publish_extent=True)


upstream = cell.stock(cytosol, "tgn_active_arfrp1", U)
soluble = cell.stock(cytosol, "recruitable_arl1", U)
local = cell.stock(cytosol, "tgn_active_arl1", U)
golgin = cell.stock(cytosol, "soluble_golgin245_sites", U)
docked = cell.stock(cytosol, "arl1_golgin245", U)
held = cell.stock(cytosol, "arl1_golgin245_pheta_carrier", U)
route = GolginCapture(upstream=upstream, soluble=soluble, local=local, golgin=golgin,
                      docked=docked, held=held, cargo=inward, returned=golgi,
                      garp=membrane, ready=ready, cis=cis)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {
    upstream: 0 * U, soluble: 0 * U, local: 0 * U, golgin: 1 * U, docked: 0 * U, held: 0 * U,
}
