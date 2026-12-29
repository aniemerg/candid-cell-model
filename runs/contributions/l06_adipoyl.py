"""Conditional hepatic late dicarboxylate oxidation. At equal C8
keto ester and limiting local CoA compare sustained ACAA1 use and
CRAT delivery with different ACOT8 availability. C8 yields C2 plus
C6. Each C6 hydrolysis restores the free CoA used in thiolysis.
Retain adipate pending resolution of peroxisomal exit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_acot8 import active, coa
from runs.contributions.l08_acot4 import acetyl, acaa1
from runs.contributions.l12_acot8 import ThioesterHydrolysis, peroxisome
from runs.nuclear_inventory import cell


class DicarboxylateSplit(Component):
    source = (
        "PMID 16141203 peroxisomal dicarboxylate shortening. Assume "
        "ACAA1 accepts 3-oxosuberoyl-CoA at l08_acot4 straight-chain "
        "dilute coefficient. No rate preference or upstream C8 supply inferred."
    )
    enzyme: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    c2: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    activity = parameter(1/(U*U*T), nonnegative=True)
    split = cycle(rate=activity * enzyme * keto * free,
                  per_cycle=[move(1, keto, c2), move(1, free, shorter)], publish_extent=True)


class AdipateRelease(ThioesterHydrolysis):
    source = (
        "MAR04447 RHEA:40584, PMID 16141203 expressed ACOT8 "
        "dicarboxylyl thioester assays. Borrow 1/(U T) dilute scale "
        "and 1 U CoASH feedback from l12_acot8, water and H+ buffered."
    )


keto, adipoyl, acid = (cell.stock(peroxisome, name, U) for name in (
    "3_oxosuberoyl_coa", "adipoyl_coa", "adipate",
))
parts: tuple[Component, ...] = (
    DicarboxylateSplit(enzyme=acaa1, keto=keto, free=coa, c2=acetyl, shorter=adipoyl),
    AdipateRelease(enzyme=active, substrate=adipoyl, acid=acid, coa=coa),
)
start: dict[Stock, Quantity] = {keto: 0 * U, adipoyl: 0 * U, acid: 0 * U}
