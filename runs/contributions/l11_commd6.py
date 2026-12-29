"""Vary COMMD6 with fixed COMMD1 and Retriever inputs and initially
empty kit. Follow beta1 recycling and DENND10 availability for Rab27B.
Each completed partner set, CCC and subsequent Commander unit contains
one COMMD6. Preassembled Commander is a separate initial cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_commd1 import kit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RingPreparation(Component):
    source = (
        "Q7Z4G1 PMIDs 37172566 and 38459129 human Commander structures. "
        "One COMMD6 per heterodecamer. Resolve COMMD6 from the "
        "COMMD2-10 plus CCDC22/93 partner set upstream of COMMD1. "
        "Treat remainder as stoichiometric supply, without requiring "
        "a stable incomplete ring. Order assumed. Borrow COMMD1 "
        "1/(U T) association and negligible dissociation over pulse."
    )
    subunit: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    prepare = cycle(rate=binding * subunit * remainder,
                    per_cycle=[move(1, remainder, assembled), spend(1, subunit)], publish_extent=True)


class RingContact(SkaPairing):
    source = (
        "Q86VX2 PDB 8ESD human COMMD7:9 and COMMD5:10 heterodimers "
        "within a tetramer. Test reversible dimerization before tetramer "
        "assembly. Assume 1/(U T) association as for CCC closure and "
        "2 T free interface lifetime. Count a single 7 and 9 through "
        "tetramer, partner set and completed Commander. Compare kit "
        "delivery with COMMD9 limiting at fixed COMMD6."
    )


seven, nine, pair79, pair510, tetramer, other = inputs = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_commd7", "free_commd9", "commd7_9", "commd5_10",
        "commd7_9_5_10", "commd2_3_4_8_ccdc22_ccdc93_sets",
    )
)
six = cell.stock(cytosol, "free_commd6", U)
remainder = cell.stock(cytosol, "commd2_3_4_5_7_8_9_10_ccdc22_ccdc93_sets", U)
parts: tuple[Component, ...] = (
    RingContact(first=seven, second=nine, pair=pair79).named("commd7_9_pair"),
    RingContact(first=pair79, second=pair510, pair=tetramer).named("commd7_9_5_10_join"),
    Access(pool=pair79).named("commd7_9_access"),
    Access(pool=tetramer).named("commd7_9_5_10_access"),
    RingPreparation(subunit=tetramer, remainder=other, assembled=remainder).named("commd7_set"),
    RingPreparation(subunit=six, remainder=remainder, assembled=kit),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*inputs, six, remainder)}

