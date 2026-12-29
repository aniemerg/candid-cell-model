"""PMID 16030253, human snurportin cap recognition. PMC1630493
supports basal somatic entry. Retain basal delivery of trimethyl U2
at the Sm rate. Resolve the former extra hazard through the same
cytosolic carrier, importin and nuclear return pool as U1. Assume
concerted reassociation with SMN. No second cap methylation.

Compare U1 delivery after a U2 cap pulse at matched receptor supply.
Loaded holds one each of U2, SMN, SNUPN and KPNB1. Count one Ran-GTP
transferred to KPNB1 per arrival. Existing XPO1 export returns SNUPN.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow, spend
from runs.contributions import l04_snupn as u1, l07_tgs1 as caps
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class U2Transit(Component):
    source = (
        "Assume nominal extra 1/T capture at unit partners and 1 T "
        "arrival at unit nuclear Ran-GTP, borrowing U1 kinetics."
    )
    direct: Flow = reads_flow(U / T)
    tri: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    smn: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    basal = control(target=direct, replace=caps.delivery.transit * tri)
    assemble = cycle(rate=capture * tri * carrier * smn * beta,
                     per_cycle=[move(1, tri, loaded), spend(1, carrier), spend(1, smn), spend(1, beta)])
    enter = cycle(rate=u1.route.release * ran * loaded,
                  per_cycle=[move(1, loaded, delivered), move(1, ran, complexed),
                             form(1, reserve), form(1, inside)], publish_extent=True)


loaded = cell.stock(cytosol, "kpnb1_snupn_smn_u2", U)
maturation = next(part for part in caps.parts if isinstance(part, caps.U2CapMaturation))
parts: tuple[Component, ...] = (
    Access(pool=caps.tri).named("u2_trimethyl_access"),
    Access(pool=u1.cap.carrier).named("free_snupn_access"),
    U2Transit(direct=maturation.assisted, tri=caps.tri, carrier=u1.cap.carrier,
              smn=u1.cap.smn.smn, beta=u1.imp.target, loaded=loaded, ran=u1.pore.ran_gtp,
              complexed=u1.imp.complexed, reserve=u1.reserve, inside=u1.inside, delivered=caps.free_u2),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}
