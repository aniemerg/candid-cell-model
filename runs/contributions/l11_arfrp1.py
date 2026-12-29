"""Optional ARFRP1-dependent capture of PHETA1 return carriers.

Add active ARFRP1 and recruitment-competent ARL1 with PHETA cargo.
Compare free TGN SNAREs and returned cargo with recruitment disabled.
Held counts one carrier, two ARL1 and one golgin dimer. Docked counts the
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
        "ARL1 membrane insertion. R-HSA-6814091 and PMID 14580338 "
        "support two ARL1-GTP per golgin-245 GRIP dimer. Assume sequential "
        "binding, a stable dimer and cargo capture only after the second "
        "encounter. Test PHETA cargo eligibility alongside "
        "its original route. Assume capture commits to GARP-assisted "
        "fusion. Borrow 1 T association, 2 T residence from ARL5B and "
        "AP5 pairing at unit GARP. Cap access at two unit binding hazards."
    )
    upstream: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    golgin: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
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
    partial_access = share(partial, capacity=ceiling * partial, grant=proportional)
    dock_access = share(docked, capacity=ceiling * docked, grant=proportional)
    traffic = share(cargo, capacity=ceiling * cargo, grant=proportional)
    recruit = flow(source=soluble, target=local, rate=recruitment * upstream * soluble)
    detach = flow(source=local, target=soluble, rate=release * local)
    first = cycle(rate=association * local * golgin,
                  per_cycle=[move(1, golgin, partial), spend(1, local)])
    dissociate = cycle(rate=release * partial,
                       per_cycle=[move(1, partial, golgin), form(1, local)])
    dock = cycle(rate=association * local * partial,
                 per_cycle=[move(1, partial, docked), spend(1, local)])
    undock = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, partial), form(1, local)])
    capture = cycle(rate=association * docked * cargo,
                    per_cycle=[move(1, docked, held), spend(1, cargo)])
    fuse = cycle(rate=pairing * garp * held * ready,
                 per_cycle=[move(1, held, docked), form(1, returned), move(1, ready, cis)],
                 publish_extent=True)


upstream = cell.stock(cytosol, "tgn_active_arfrp1", U)
soluble = cell.stock(cytosol, "recruitable_arl1", U)
local = cell.stock(cytosol, "tgn_active_arl1", U)
golgin = cell.stock(cytosol, "soluble_golgin245_sites", U)
partial = cell.stock(cytosol, "single_arl1_golgin245_dimer", U)
docked = cell.stock(cytosol, "arl1_golgin245", U)
held = cell.stock(cytosol, "arl1_golgin245_pheta_carrier", U)
route = GolginCapture(upstream=upstream, soluble=soluble, local=local, golgin=golgin,
                      partial=partial, docked=docked, held=held, cargo=inward, returned=golgi,
                      garp=membrane, ready=ready, cis=cis)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {
    upstream: 0 * U, soluble: 0 * U, local: 0 * U, golgin: 1 * U, partial: 0 * U, docked: 0 * U, held: 0 * U,
}
