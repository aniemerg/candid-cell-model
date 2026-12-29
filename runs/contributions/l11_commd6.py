"""Vary COMMD6 with fixed COMMD1 and Retriever inputs and initially
empty kit. Follow beta1 recycling and DENND10 availability for Rab27B.
Each completed partner set, CCC and subsequent Commander unit contains
one COMMD6. Preassembled Commander is a separate initial cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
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


six = cell.stock(cytosol, "free_commd6", U)
remainder = cell.stock(cytosol, "commd2_3_4_5_7_8_9_10_ccdc22_ccdc93_sets", U)
parts: tuple[Component, ...] = (
    RingPreparation(subunit=six, remainder=remainder, assembled=kit),
)
start: dict[Stock, Quantity] = {six: 0 * U, remainder: 0 * U}
