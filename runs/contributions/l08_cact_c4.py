"""MAR04674. Compare ACADS delivery and matrix carnitine availability
after a peroxisomal straight C4 pulse with and without local CRAT.
PMC9898754 Table 1 recombinant human CRAT supports short chain
turnover. Use a finite butyryl-CoA input. No assumed continued
shortening from C8. Distinguish isobutyryl from straight C4.

Reuse paired C3 coefficients for C4 under dilute conditions.
PMC7829553 leaves the human peroxisomal transporter unresolved.
Keep SLC25A20 on mitochondria. Sum C4 across free acyl-CoA and
carnitine esters at each location. Net peroxisome to matrix transfer
liberates one local CoA and uses one matrix CoA before ACADS.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share,
)
from runs.contributions.l03_butyrylcarnitine import ester
from runs.contributions.l08_cact_reverse import EsterReturn as CACT, carrier, carnitine, inner
from runs.contributions.l08_perox_crat import EsterReturn, PeroxisomalBuffer, active, local, coa, peroxisome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


butyryl = cell.stock(peroxisome, "butyryl_coa", U)
lumen = cell.stock(peroxisome, "butyrylcarnitine", U)
cyt = cell.stock(cytosol, "butyrylcarnitine", U)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    PeroxisomalBuffer(enzyme=active, donor=butyryl, carnitine=local, ester=lumen,
                      free=coa).named("peroxisomal_c4_transfer"),
    EsterReturn(inside=lumen, outside=cyt, free_in=local,
                free_out=carnitine).named("peroxisomal_c4_exchange"),
    CACT(active=carrier, outer=inner, matrix=carnitine, acyl_c=ester,
         acyl_m=cyt).named("butyrylcarnitine_entry"),
    CACT(active=carrier, outer=carnitine, matrix=inner, acyl_c=cyt,
         acyl_m=ester).named("butyrylcarnitine_exit"),
    Access(pool=lumen).named("peroxisomal_butyrylcarnitine_access"),
    Access(pool=cyt).named("cytosolic_butyrylcarnitine_access"),
    Access(pool=ester).named("matrix_butyrylcarnitine_access"),
    SharedDraw(pool=butyryl).named("peroxisome_butyryl_coa_shared_draw"),
)
start: dict[Stock, Quantity] = {butyryl: 0 * U, lumen: 0 * U, cyt: 0 * U}
