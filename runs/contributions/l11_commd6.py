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
        "Q86VX2 Q9GZQ3 PDB 8ESD human COMMD7:9 and COMMD5:10 heterodimers "
        "within a tetramer. Test reversible dimerization before tetramer "
        "assembly. Assume 1/(U T) association as for CCC closure and "
        "2 T free interface lifetime. Count a single 7 and 9 through "
        "tetramer, partner set and completed Commander. Likewise count one 5 and 10. Compare kit "
        "delivery with COMMD9 limiting at fixed COMMD6."
    )


class SecondArm(SkaPairing):
    source = (
        "UniProt Q86X83 and Q9H0A8 PMIDs 37172566, 38459129 COMMD2:3 "
        "and COMMD4:8 in human Commander. Assume paired inputs meet "
        "one CCDC22/93 scaffold sequentially before ring closure. Use "
        "the same 1/(U T) encounter and 0.5/T escape for each contact. "
        "Vary free COMMD2 at matched COMMD3 and follow Retriever use."
    )


two, three, pair23, four, eight, pair48, scaffold, staged = second = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_commd2", "free_commd3", "commd2_3", "free_commd4", "free_commd8",
        "commd4_8", "available_ccdc22_ccdc93", "commd2_3_ccdc22_ccdc93",
    )
)
five, ten, seven, nine, pair79, pair510, tetramer, other = inputs = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_commd5", "free_commd10", "free_commd7", "free_commd9", "commd7_9", "commd5_10",
        "commd7_9_5_10", "commd2_3_4_8_ccdc22_ccdc93_sets",
    )
)
six = cell.stock(cytosol, "free_commd6", U)
remainder = cell.stock(cytosol, "commd2_3_4_5_7_8_9_10_ccdc22_ccdc93_sets", U)
parts: tuple[Component, ...] = (
    SecondArm(first=two, second=three, pair=pair23).named("commd2_3_pair"),
    SecondArm(first=four, second=eight, pair=pair48).named("commd4_8_pair"),
    SecondArm(first=pair23, second=scaffold, pair=staged).named("commd2_3_stage"),
    SecondArm(first=staged, second=pair48, pair=other).named("commd4_8_stage"),
    *(Access(pool=s).named("commd_arm_access_" + label) for s, label in (
        (pair23, "23"), (pair48, "48"), (staged, "staged"), (other, "assembled"))),
    RingContact(first=five, second=ten, pair=pair510).named("commd5_10_pair"),
    Access(pool=pair510).named("commd5_10_access"),
    RingContact(first=seven, second=nine, pair=pair79).named("commd7_9_pair"),
    RingContact(first=pair79, second=pair510, pair=tetramer).named("commd7_9_5_10_join"),
    Access(pool=pair79).named("commd7_9_access"),
    Access(pool=tetramer).named("commd7_9_5_10_access"),
    RingPreparation(subunit=tetramer, remainder=other, assembled=remainder).named("commd7_set"),
    RingPreparation(subunit=six, remainder=remainder, assembled=kit),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*inputs, *second, six, remainder)}



