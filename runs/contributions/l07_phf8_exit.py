"""Stop H4K20me1 removal on mitotic PHF8 release.

R-HSA-2172678, PMID 20622854 Fig 4. In human cells both S33
and S84 phosphorylation support PHF8 dissociation in prophase.
Lump either first mark. Assume activity persists while singly
modified, with rapid second-site access before spontaneous release.
Treat the released double-marked population as refractory for
this interval. Dephosphorylation after mitosis is outside scope.

Use the common mitotic interval as a coarse gate, assuming nuclear
access by cyclin B1-CDK1 and ATP before envelope breakdown. At equal
docked PHF8 change active kinase and follow H4K20me1 available
to L3MBTL1. Count a K4me3 contact through both bound states, one
ADP per transfer and no methyl loss from eviction itself.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_phf8_k20 as p
from runs.contributions.l01_gravin import pair, atp_c, adp_c
from runs.contributions.l07_mis18 import renewal
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Phf8Eviction(Component):
    source = "Borrow CENP-T CDK1 scale 1/(U² T) per unmarked site. No measured site preference."
    kinase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    _k = transfer * kinase * donor * renewal.mitotic
    first = cycle(rate=2 * _k * docked, per_cycle=[move(1, docked, single), move(1, donor, spent)])
    second = cycle(rate=_k * single, per_cycle=[spend(1, single), form(1, displaced),
                   form(1, tail), move(1, donor, spent)], publish_extent=True)


single = cell.stock(nucleus, "phf8_one_pser_k4me3", U)
released = cell.stock(nucleus, "phf8_ps33_ps84", U)
start: dict[Stock, Quantity] = {single: 0 * U, released: 0 * U}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=p.bound).named("phf8_docked_access"),
    Phf8Eviction(kinase=pair, docked=p.bound, single=single, displaced=released,
                 tail=p.me3, donor=atp_c, spent=adp_c),
    p.K20Removal(bound=single, di=p.h4k20me1, mono=p.k20, keto=p.carbon.keto, oxygen=p.oxygen,
                 succinate=p.carbon.succinate, gas=p.carbon.gas, carbon=p.released).named("phf8_single_k20"),
)
