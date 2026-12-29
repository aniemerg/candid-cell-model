"""PMID 35188580. TSSC4 contacts PRPF8 and SNRNP200, inhibiting
helicase activity during U5 assembly. Represent the inhibited fraction
on existing TSSC4-bound U5, with PRPF8 implicit. Resolve one SNRNP200
per occupied particle. Assume relief on tri-particle completion and
immediate return to the existing available activity pool. This counts
helicase availability without implying physical ejection from U5.

Compare fixed TSSC4 and U5 at low versus ample U4/U6 for ATP-dependent
U4 release at pre-B. Include occupied among TSSC4, U5 and SNRNP200
totals. Only available helicase can turn over or remodel pre-B.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_tssc4 as assembly, l04_u46 as major
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ProtectedJoining(Component):
    source = "Borrow assisted joining rate 4/(U T). No extra ATP use during inhibition."
    occupied: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    loading = parameter(4 / (U * T), nonnegative=True)
    join = cycle(rate=loading * occupied * partner,
                 per_cycle=[move(1, occupied, assembled), spend(1, partner), form(1, helicase),
                            form(1, factor), form(1, chaperone)], publish_extent=True)


occupied = cell.stock(nucleus, "tssc4_u5_inhibited_brr2", U)
parts: tuple[Component, ...] = (
    Access(pool=major.helicase).named("snrnp200_access"),
    Access(pool=occupied).named("tssc4_brr2_access"),
    # Match TSSC4:U5 capture 2/(U T), residence 2 T.
    CapPartner(cap=assembly.held, partner=major.helicase, occupied=occupied).named("tssc4_brr2"),
    ProtectedJoining(occupied=occupied, partner=major.pair, factor=assembly.factor,
                     helicase=major.helicase, chaperone=major.sart3, assembled=major.retained),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
