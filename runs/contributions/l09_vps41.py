"""P49754. doi:10.1038/ncomms2360 supports VPS41 and VAMP7
in TGN to late endosome LAMP transport. Select LAMP2A as a
conditional LAMP2 cargo. Assume exchange between endosomal VAMP7
and the carrier pool. Keep this VPS41 cohort separate from HOPS.
Compare lysosomal GAPDH delivery and BLOC-3 cargo arrival at fixed
VAMP7 and variable VPS41. Count each arriving LAMP2A unit using
the docking-set convention of l02_lamp2a.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lamp2a import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_agfg1 import ready, nsf, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LampCarrier(Component):
    source = (
        "Assume one carrier unit retains one VPS41 and one VAMP7 "
        "until fusion. Other SNAREs in excess. Use unit-input 1 T "
        "loading, fusion and endolysosomal maturation intervals. "
        "Borrow one NSF ATP budget unit per reset. Buffer water."
    )
    cargo: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    lysosomal: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    fusion = parameter(1 / T, nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    recovery = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=capture * cargo * adaptor * vamp,
                 per_cycle=[move(1, cargo, carrier), spend(1, adaptor), spend(1, vamp)])
    fuse = cycle(rate=fusion * carrier,
                 per_cycle=[move(1, carrier, late), form(1, adaptor), form(1, cis)])
    reset = cycle(rate=recovery * motor * cis * atp,
                  per_cycle=[move(1, cis, vamp), move(1, atp, adp), form(1, pi)])
    deliver = flow(source=late, target=lysosomal, rate=maturation * late, publish_total=True)


cargo, adaptor, carrier, cis, late = (
    cell.stock(cytosol, name, U) for name in (
        "tgn_lamp2a_sets", "available_carrier_vps41", "vps41_vamp7_lamp2a",
        "late_endosome_cis_vamp7", "late_endosome_lamp2a",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=ready).named("ready_vamp7_access"),
    LampCarrier(cargo=cargo, adaptor=adaptor, vamp=ready, carrier=carrier, cis=cis,
                late=late, lysosomal=receptor, motor=nsf, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, adaptor, carrier, cis, late)}
