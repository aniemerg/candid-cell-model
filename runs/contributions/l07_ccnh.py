"""P51946. PMID 8521818 supports MAT1-dependent assembly of
human CDK7-cyclin H with kinase activity in vitro. Count a 1:1:1
trimer. Select a mature CDK7 cohort, with no inference that
unpartnered kinase is active. Share the existing nuclear CAK
supply and loss and its TFIIH partition. Total hepatocyte cyclin H
(36500 copies/cell, PMID 35579278) cannot set free nuclear units.

At matched competent CDK7 and MAT1 vary extra cyclin H. Compare
CDK4 T172 phosphorylation, UBTF-ready slots and 47S RNA delivery
in the existing G1 context. TFIIH recruitment can retain part of
the CAK pool. Count each subunit once free or once per free CAK
or holo-TFIIH, allowing for existing intact supply and retirement.
Exclude subunit turnover during the short assembly interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cdk4_release import cak
from runs.nuclear_inventory import cell, nucleus


class CakCompletion(Component):
    source = (
        "Lump assembly without an obligatory intermediate. Assume "
        "1 T encounter at unit partners and 20 T residence, twice "
        "the assumed intact lifetime to represent stable assembly."
    )
    kinase: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    stabilizer: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.05 / T, nonnegative=True)
    join = cycle(rate=association * kinase * cyclin * stabilizer,
                 per_cycle=[move(1, kinase, trimer), spend(1, cyclin), spend(1, stabilizer)],
                 publish_extent=True)
    split = cycle(rate=release * trimer,
                  per_cycle=[move(1, trimer, kinase), form(1, cyclin), form(1, stabilizer)])


cdk7, cyclin, mat1 = (
    cell.stock(nucleus, key, U) for key in ("free_cdk7", "free_cyclin_h", "free_mat1")
)
parts: tuple[Component, ...] = (
    CakCompletion(kinase=cdk7, cyclin=cyclin, stabilizer=mat1, trimer=cak),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cdk7, cyclin, mat1)}
