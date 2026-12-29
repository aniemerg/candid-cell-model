"""Compare a supplemental endosomal WLS pulse with and without
DOP1B at fixed ATP9A and palmitoleoyl donor. Follow WNT3A export.
Count WLS through loss, carriers, Golgi, ER and occupied escorts.
Only trace the added pulse through its first return. Later rounds
retain the existing lumped return in WntProcessing.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_porcn, l08_ap5, l11_atp9a, l11_vps26b
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WlsRecovery(Component):
    source = (
        "Q9Y3R5 PMID 30213940 human SNX3 association with MON2, DOPEY2 "
        "and ATP9A, functional evidence in worm. Hypothesize a DOP1B "
        "sensitive fraction in human cells, allowing paralog compensation "
        "outside the pulse. Assume saturating MON2, SNX3 and energy, "
        "rapid sharing of VPS26B trimers as a retromer proxy. Borrow "
        "VPS26B unit capture and 0.25/T retention scales with 1 U "
        "half-availability for each accessory factor. Dev Cell 2014 "
        "S1534580714001683 endogenous WLS Golgi to ER return. Assume "
        "nonlimiting ER targeting, borrow COPI 0.8/T transit."
    )
    dop: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    endosomal: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    lost: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    diversion = parameter(0.25 / T, nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    rescue = flow(source=endosomal, target=carrier,
                  rate=capture * endosomal * coat * dop / (dop + 1 * U) * pump / (pump + 1 * U),
                  publish_total=True)
    miss = flow(source=endosomal, target=lost, rate=diversion * endosomal)
    restore = flow(source=golgi, target=er, rate=transit * golgi, publish_total=True)


dop, wls, mobile, lost, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "endosomal_dop1b", "endocytosed_wls", "retrieval_carrier_wls",
        "lysosome_destined_wls", "returned_golgi_wls",
    )
)
parts: tuple[Component, ...] = (
    WlsRecovery(dop=dop, pump=l11_atp9a.active, coat=l11_vps26b.free,
                endosomal=wls, carrier=mobile, lost=lost, golgi=golgi, er=l03_porcn.escort),
    Access(pool=wls).named("endosomal_wls_access"),
    l08_ap5.Arrival(mobile=mobile, ready=l08_ap5.ready, cis=l08_ap5.cis,
                    arrived=golgi).named("wls_golgi_fusion"),
    synthesis(dop, 0 * U / T, source="Optional DOP1B pulse without replenishment."),
    degradation(dop, 0.1 / T, source="Borrow ATP9A 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
