"""A conditional sorting model with one tagged, dual-route receptor pulse.

Q9NW61 rows 717477 and 717486 support interaction with Q8N4B1 (PHETA1).
Rows 865795 and 892152 infer trafficking functions from ancestry. PMID
21233288, cultured cell experiments, links IPIP27A/B to surface and TGN
recycling. No direct evidence establishes the sign of PLEKHJ1 action.
Assume its bound PHETA1 is unavailable to either route. This limiting
case can be removed by disabling association.

UPB-Q01968-Q8N4B1. PMID 20133602 and 21233288: PHETA1 also binds the
ASH-RhoGAP-like domain of OCRL, and the IPIP27 proteins link OCRL to
recycling toward both destinations. OCRL-bound PHETA1 therefore keeps
sorting at the free rate here. Whether OCRL binding raises or is
required for sorting is not settled by those abstracts, so equal
competence is the assumed, replaceable middle case. This file owns
the paired stock. l01b_pheta1_ocrl owns its formation and its lipid use.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l08_ap5 as tgn, l11_exocyst as pm
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalReturn(Component):
    source = (
        "Assume 1:1 reversible occupancy with 1 T residence. Use identical "
        "branch requests at half of the AP-5 capture scale, no directional "
        "preference. Downstream delays and competition for shared fusion "
        "capacity can change the fraction arriving on each side within 4 T. "
        "One tagged receptor load per vesicle. Stop at delivery."
    )
    partner: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    outward: Stock = reads_amount(U)
    inward: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    sorting = parameter(0.5 / (U * T), nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(cargo, capacity=limit * cargo, grant=proportional)
    bind = cycle(
        rate=binding * partner * mobile,
        per_cycle=[spend(1, partner), spend(1, mobile), form(1, occupied)],
    )
    split = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, mobile), form(1, partner)],
    )
    # Free and OCRL-bound PHETA1 both sort. PLEKHJ1-bound PHETA1 does not.
    send_surface = flow(source=cargo, target=outward, rate=sorting * (partner + engaged) * cargo)
    send_golgi = flow(source=cargo, target=inward, rate=sorting * (partner + engaged) * cargo)


partner = cell.stock(cytosol, "endosomal_pheta1", U)
engaged = cell.stock(cytosol, "endosomal_pheta1_ocrl", U)
mobile = cell.stock(cytosol, "available_plekhj1", U)
occupied = cell.stock(cytosol, "plekhj1_pheta1", U)
cargo = cell.stock(cytosol, "pheta_receptor_pulse", U)
outward = cell.stock(cytosol, "pheta_outbound", U)
held = cell.stock(cytosol, "pheta_exocyst_held", U)
surface = cell.stock(cytosol, "pheta_returned_surface", U)
inward = cell.stock(cytosol, "pheta_inbound", U)
golgi = cell.stock(cytosol, "pheta_returned_tgn", U)
sorting = EndosomalReturn(partner=partner, engaged=engaged, mobile=mobile, occupied=occupied,
                          cargo=cargo, outward=outward, inward=inward)
recycle = pm.Exocyst(mobile=outward, free=pm.free, bound=held, membrane=surface,
                     ready=pm.ready, cis=pm.cis).named("pheta_surface")
retrieve = tgn.Arrival(mobile=inward, ready=tgn.ready, cis=tgn.cis, arrived=golgi).named("pheta_tgn")
parts: tuple[Component, ...] = (
    sorting, recycle, retrieve,
    # PLEKHJ1 and OCRL (l01b_pheta1_ocrl) both draw on free PHETA1.
    Access(pool=partner).named("endosomal_pheta1_access"),
)
# Stable adaptor pulse. Add cargo and vary mobile. Count held in both
# total receptor and total exocyst. A zero delivered total has no fraction.
start: dict[Stock, Quantity] = {
    partner: 1 * U, engaged: 0 * U, mobile: 0 * U, occupied: 0 * U, cargo: 0 * U,
    outward: 0 * U, held: 0 * U, surface: 0 * U, inward: 0 * U, golgi: 0 * U,
}
