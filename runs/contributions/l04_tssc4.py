"""doi:10.1038/s41467-021-23934-y, human U5 maturation and recycling.
Assume TSSC4 engages a PRPF6-bearing U5 particle and leaves upon
joining U4/U6. Resolve an assisted route alongside spontaneous joining.
Release SART3 once. The resulting tri-particle still awaits SANS.
At matched U4/U6 compare TSSC4 pulses for U5 left to minor splicing.
Count held with both TSSC4 and U5 until release or incorporation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_u46 as major
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class AssistedJoining(Component):
    source = "Assume twofold enhancement over major joining. No rate inference from depletion."
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    loading = parameter(4 / (U * T), nonnegative=True)
    join = cycle(rate=loading * held * partner,
                 per_cycle=[move(1, held, assembled), spend(1, partner),
                            form(1, factor), form(1, chaperone)], publish_extent=True)


factor = cell.stock(nucleus, "available_tssc4", U)
held = cell.stock(nucleus, "tssc4_u5", U)
parts: tuple[Component, ...] = (
    CapPartner(cap=major.u5, partner=factor, occupied=held).named("tssc4_u5_binding"),
    Access(pool=held).named("tssc4_u5_access"),
    Access(pool=major.pair).named("sart3_pair_access"),
    AssistedJoining(held=held, partner=major.pair, factor=factor,
                    chaperone=major.sart3, assembled=major.retained),
)
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}
