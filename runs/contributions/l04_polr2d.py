"""O15514 and P30876, human 12-subunit Pol II. The cytosolic
assembly study doi:10.1038/s41467-026-76334-5 supports complete Pol II
and RPB2-containing intermediates. Allocate one RPB4:7 stalk to the
existing cytosolic supply path. Reserve remaining subunits together,
without inferring physical contact between RPB4 and RPB2 or prescribing
assembly order. GPN and RPAP3 still govern downstream delivery.

Keep independent nuclear stalk pulses in l06_rpb47. Vary cytosolic
POLR2D at matched C:J, B:I and remaining subunit inputs for free B
and GPN client delivery. Count one D per stalk and subsequent set,
including mature polymerase. No extra transcription flux assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_polr2j as core
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


fourth, seventh, stalk, rest = (
    cell.stock(cytosol, name, U) for name in (
        "cytosolic_polr2d", "cytosolic_polr2g", "cytosolic_rpb4_rpb7", "rpb1_5_6_8_10_12_sets",
    )
)
parts: tuple[Component, ...] = (
    # Borrow 1 T unit capture and 2 T residence from the nuclear stalk.
    CapPartner(cap=fourth, partner=seventh, occupied=stalk,
               association=1 / (U * T)).named("cytosolic_pol_ii_stalk"),
    Access(pool=stalk).named("cytosolic_stalk_access"),
    core.CoreCapture(core=stalk, partners=rest, allotment=core.others).named("pol_ii_stalk_reservation"),
    *(part for key, protein in (("polr2d", fourth), ("polr2g", seventh)) for part in (
        Access(pool=protein).named(key + "_cytosolic_access"),
        synthesis(protein, 0 * U / T, source="Optional cytosolic subunit supply."),
        degradation(protein, 0.05 / T, source="Borrow free POLR2B 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fourth, seventh, stalk, rest)}
