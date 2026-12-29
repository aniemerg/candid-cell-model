"""Resolve structural and catalytic WBSCR22:TRMT112 functions.

R-HSA-6790982 and human HEK293 complementation in PMID 25525153
support G1639 methylation and a separable requirement for WBSCR22
during maturation. Follow a subset of the ordinary pre-40S exit.
Exclude particles already in the EMG1-resolved pathway to avoid
drawing on them twice. Other sites are unresolved on this cohort.
Count one assembled heterodimer per occupied particle and one SAM
per N7 methyl. The marked form cannot accept a second methyl group.

At fixed heterodimer vary methyl transfer, then vary enzyme supply
at fixed transfer. Compare SAH production and mature 40S delivery
to the spare 60S pool. Both bound forms can finish at equal rates.
Include waiting and both occupied forms in the subunit total, both
occupied forms in enzyme abundance. Nuclear export and cytoplasmic
finishing are folded into release. Ignore protons.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, move, parameter, proportional, reads_amount, reads_flow, share, spend
from runs.contributions import l05_processome as ssu, l07_kmt2a as donor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LateNuclearProcessing(Component):
    source = (
        "PMID 25525153. Assume 10% resolved, 1/T capture at unit "
        "heterodimer, 1/T transfer at 4 U SAM, 1 T mean processing "
        "like ordinary transit, and 2/T shared access ceilings."
    )
    ordinary: Flow = reads_flow(U / T)
    precursor: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    fraction = parameter(0.1, within=(0, 1))
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    competition = share(bound, capacity=ceiling * bound, grant=proportional)
    bypass = control(target=ordinary, replace=ordinary.baseline * (1 - fraction))
    enter = flow(source=precursor, target=waiting, rate=fraction * ssu.supply.transit * precursor)
    bind = cycle(rate=capture * waiting * enzyme,
                 per_cycle=[spend(1, waiting), spend(1, enzyme), form(1, bound)])
    methylate = cycle(rate=transfer * sam * bound,
                      per_cycle=[move(1, sam, sah), move(1, bound, marked)], publish_extent=True)
    finish = cycle(rate=exit_rate * bound,
                   per_cycle=[move(1, bound, mature), form(1, enzyme)], publish_extent=True)
    finish_marked = cycle(rate=exit_rate * marked,
                          per_cycle=[move(1, marked, mature), form(1, enzyme)], publish_extent=True)


active = cell.stock(nucleus, "active_wbscr22_trmt112", U)
waiting = cell.stock(nucleus, "pre40s_g1639", U)
bound = cell.stock(nucleus, "wbscr22_pre40s_g1639", U)
marked = cell.stock(nucleus, "wbscr22_pre40s_m7g1639", U)
route = LateNuclearProcessing(ordinary=ssu.supply.finish, precursor=ssu.immature, waiting=waiting,
                              enzyme=active, bound=bound, marked=marked, mature=ssu.mature,
                              sam=donor.sam, sah=donor.sah)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Effective nuclear supply of assembled heterodimers."),
    degradation(active, 0.1 / T, source="Borrow EMG1 10 T lifetime for free enzyme."),
)
start: dict[Stock, Quantity] = {active: 1 * U, waiting: 0 * U, bound: 0 * U, marked: 0 * U}
