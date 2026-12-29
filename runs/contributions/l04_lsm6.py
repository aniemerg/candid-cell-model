"""PMID 22001694. LSm657 is an assembly intermediate common to
both heptamers. Borrow the LSm57 and 657 groupings for a human pulse,
pooling solution oligomers by trimer equivalents. LSM6 and LSM2 meet
in completed rings. No isolated interaction between them assumed.

Allocate one LSM4 per trimer to the existing matched sets. This final
bookkeeping step reserves LSM4 without positing a physical tetramer.
Compare matched LSM2:3 and LSM5:7 with and without LSM6 for U6 supply
and decay-ring formation. Each trimer, set or ring carries one LSM6.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_lsm2 as rings
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LsmPartnerSet(Component):
    source = "Assume 1 T matching delay at unit LSM4, borrowing LSM2:3 capture."
    fourth: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    reserve = cycle(rate=capture * fourth * trimer,
                    per_cycle=[move(1, trimer, partners), spend(1, fourth)], publish_extent=True)


fourth, sixth, pair, trimer = (cell.stock(cytosol, name, U) for name in
                                ("available_lsm4", "available_lsm6", "lsm5_lsm7", "lsm6_lsm5_lsm7"))
parts: tuple[Component, ...] = (
    # Same 1 T unit capture and 2 T mean residence as the partner LSM2:3.
    CapPartner(cap=pair, partner=sixth, occupied=trimer, association=1 / (U * T)).named("lsm657_join"),
    Access(pool=trimer).named("lsm657_access"),
    LsmPartnerSet(fourth=fourth, trimer=trimer, partners=rings.partners),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fourth, sixth, pair, trimer)}


# Q9UK45:Q9Y4Y9, PMID 15231747. Use the observed interaction to
# resolve the existing paired input, assuming the binary state is
# accessible before LSM6. Match LSM2:3 1 T unit encounter and 2 T
# residence. Vary free LSM5 at fixed LSM7 instead of preloading
# pairs. Both assembled ring types retain one of each.
fifth = cell.stock(cytosol, "available_lsm5", U)
seventh = cell.stock(cytosol, "available_lsm7", U)
parts += (
    Access(pool=pair).named("lsm57_access"),
    CapPartner(cap=fifth, partner=seventh, occupied=pair,
               association=1 / (U * T)).named("lsm57_join"),
)
start.update({fifth: 0 * U, seventh: 0 * U})
