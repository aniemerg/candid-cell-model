"""Vary retromer at fixed internal AVP-V2R-arrestin input and compare
Gs exchange, AQP2 movement and carrier production. Include occupied
retromer in site totals and one AVP and receptor phosphate in each
receptor state. No receptor recycling or ligand loss assumed here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pax2 import vip
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_avpr2_arrb import internal, arrestin
from runs.contributions.l11_vps26b import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalV2(Component):
    source = (
        "PMC3784700 vasopressin pulse and retromer termination. "
        "PMID 40136046 reports persistent Gs without requiring entry "
        "or arrestin. Test a conditional endosomal contribution at "
        "one quarter of unit surface activity, adjustable to zero. "
        "Assume Gs samples endosomes, arrestin remains tail-bound "
        "until retromer replacement and available VPS26B trimers can "
        "substitute for unspecified retromer. Borrow 1 T unit capture "
        "and site release. Leave subsequent receptor fate unresolved."
    )
    complex_: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    exchange = parameter(0.25 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    signal = cycle(rate=exchange * complex_ * trimer * donor,
                   per_cycle=[move(1, trimer, alpha), form(1, partners), move(1, donor, displaced)],
                   publish_extent=True)
    terminate = cycle(rate=binding * complex_ * site,
                      per_cycle=[move(1, complex_, occupied), spend(1, site), form(1, adaptor)])
    release = cycle(rate=exit_rate * occupied, per_cycle=[move(1, occupied, silent), form(1, site)])


occupied = cell.stock(cytosol, "retromer_avp_p_avpr2", U)
silent = cell.stock(cytosol, "sorted_internal_avp_p_avpr2", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("retromer_v2_access"),
    EndosomalV2(complex_=internal, trimer=vip.trimer, alpha=vip.active, partners=vip.partner,
                donor=vip.gtp, displaced=vip.gdp, site=free, occupied=occupied, adaptor=arrestin, silent=silent),
)
start: dict[Stock, Quantity] = {occupied: 0 * U, silent: 0 * U}
