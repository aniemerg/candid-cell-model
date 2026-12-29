"""CORUM-8242, PMID 11823439. Human extract work supports
a cyclophilin contribution to step II via PRPF18. Assume a
1:1 complex and resolve assisted capture before SLU7-dependent
ligation. Buffer any isomerization within that delay without
assigning a substrate residue. Existing unassisted ligation
remains available. Compare PRPF18 pulses at equal PPIH and U4
for PRPF3 module assembly and DHX8 delivery. One committed
junction, one PRPF18 and one PPIH per occupied intermediate.
Release the cofactor pair intact on ligation or failed capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_dhx8 as late, l04_ppih as early
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class AssistedLigation(Component):
    source = (
        "Assume 1 T unit capture and 2 T off delay, with twice "
        "the unassisted ligation hazard at matched SLU7."
    )
    pair: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    slu7: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * pair * ready,
                    per_cycle=[move(1, ready, occupied), spend(1, pair)])
    abort = cycle(rate=off * occupied,
                  per_cycle=[move(1, occupied, ready), form(1, pair)])
    ligate = cycle(rate=2 * late.prior.processing.ligation * occupied * slu7 / (1 * U),
                   per_cycle=[move(1, occupied, product), spend(1, slu7), form(1, pair)],
                   publish_extent=True)


free, pair, occupied = (
    cell.stock(nucleus, name, U) for name in ("free_prpf18", "ppih_prpf18", "ppih_prpf18_c_star")
)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("ppih_prpf18_access"),
    Access(pool=occupied).named("prpf18_c_star_access"),
    Access(pool=late.slu7).named("slu7_ligation_access"),
    # Match PRPF4 association scale and 4 T residence.
    CapPartner(cap=early.free, partner=free, occupied=pair, association=1 / (U * T),
               dissociation=0.25 / T).named("prpf18_ppih_capture"),
    AssistedLigation(pair=pair, ready=late.prior.second, occupied=occupied,
                     slu7=late.slu7, product=late.prior.ligated),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, occupied: 0 * U}
