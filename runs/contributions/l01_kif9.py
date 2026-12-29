"""Reactome R-HSA-9998055. Optional motile axoneme with mature C1.
Compare available inner arm sites and beat demand after matched spoke
delivery. Both KIF9 states retain two tubulin allotments, SPAG16, SPAG6
and SPAG17. The second also retains C2a. Allow release before remodeling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_c2a import CentralContact, CentralAccess, full
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ccdc39 import aligned, incoming, vacancy
from runs.contributions.l12_spag17 import scaffold
from runs.contributions.l12_spokes import spokes
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DistalPositioning(Component):
    source = (
        "PMID 35531639 Xenopus multiciliated cells support KIF9 dependence "
        "of distal spoke localization. Hypothesize a local motor-assisted "
        "retention route alongside basal CCDC39 insertion, without assigning "
        "long-range transport. Assume one effective ATP per assisted event "
        "and rate equal to basal at unit motor and ATP. Borrow central "
        "projection docking and release for one KIF9 set per mature segment."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    installed: Stock = reads_amount(U)
    open_arm: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    assist = cycle(rate=activity * (first + second) * site * cargo * atp,
                   per_cycle=[move(1, site, installed), spend(1, cargo), form(1, open_arm),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


motor = cell.stock(cilium, "available_kif9_sets", U)
first = cell.stock(cilium, "spag17_c2c", U)
second = cell.stock(cilium, "spag17_c2a_c2c", U)
parts: tuple[Component, ...] = (
    CentralContact(segment=scaffold, partner=motor, complex_pool=first).named("kif9_c2c"),
    CentralContact(segment=full, partner=motor, complex_pool=second).named("kif9_c2a_c2c"),
    CentralAccess(pool=motor).named("kif9_access"),
    CentralAccess(pool=aligned).named("kif9_aligned"),
    CentralAccess(pool=incoming).named("kif9_incoming"),
    DistalPositioning(first=first, second=second, site=aligned, cargo=incoming,
                      installed=spokes, open_arm=vacancy, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(motor, 0 * U / T, source="No continuous import in the optional motor pulse."),
    degradation(motor, 0.05 / T, source="Borrow axonemal motor 20 T lifetime before capture."),
)
start: dict[Stock, Quantity] = {motor: 0 * U, first: 0 * U, second: 0 * U}
