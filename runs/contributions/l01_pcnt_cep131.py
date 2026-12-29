"""PMID 22797915. Human interphase localization depends on
microtubules, dynein-dynactin, PCNT and CEP290. Compare satellite
BBS4 retention and distal CEP290 installation at matched CEP131
as core PCNT varies. Core unit counts one PCNT site, CEP290 and
CEP131. No direct interaction or centriole count inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cep290 import free, polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.contributions.l12_cep131 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoreRecruitment(Component):
    source = (
        "Assume sequential PCNT site loading and CEP131 delivery. "
        "Borrow 1 T unit capture and 2 T residence. Require available "
        "motor and dynactin with rapid reuse, 1 U track midpoint and "
        "one effective ATP per trip. Hold installed cohort stable."
    )
    site: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    installed: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    travel = parameter(1 / (U * U * U * U * T), nonnegative=True)
    load = cycle(rate=on * site * partner, per_cycle=[move(1, site, ready), spend(1, partner)])
    release = cycle(rate=off * ready, per_cycle=[move(1, ready, site), form(1, partner)])
    arrive = cycle(rate=travel * ready * cargo * motor * scaffold * atp * tracks / (1 * U + tracks),
                   per_cycle=[move(1, ready, installed), spend(1, cargo), move(1, atp, adp),
                              form(1, pi)], publish_extent=True)


site, ready, installed = (
    cell.stock(cytosol, name, U) for name in
    ("core_pcnt_sites", "core_pcnt_cep290", "core_pcnt_cep290_cep131")
)
parts: tuple[Component, ...] = (
    # CEP290 recruitment here and the pole capture of l12_pcnt_nin both
    # spend core sites, which l02_pcm1_pcnt now supplies.
    Access(pool=site).named("core_pcnt_site_access"),
    Access(pool=ready).named("pcnt_cep290_access"),
    Access(pool=mobile).named("mobile_cep131_access"),
    CoreRecruitment(site=site, partner=free, ready=ready, cargo=mobile, installed=installed,
                    motor=dynein, scaffold=dynactin, tracks=polymer,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {site: 0 * U, ready: 0 * U, installed: 0 * U}
