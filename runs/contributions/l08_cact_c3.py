"""MAR01588, O43772. doi:10.1152/physrev.00051.2021 describes
peroxisomal chain shortening and carnitine conjugate export.
PMC9898754 Table 1 supports short-chain turnover by human CRAT.
Use both extant isoforms and assume matched dilute C2/C3 transfer
and passage (1/(U² T) with enzyme, 1/(U T) for effective peroxisomal
exchange). Assume paired carnitine return on both membranes as in
l08_perox_crat and l08_cact_c2. Human peroxisomal carrier unresolved.

Compare ACOT8 free propionate formation and PCC supply from SCPx
with and without imported CRAT. Each net C3 transferred releases
one peroxisomal CoA, consumes one matrix CoA on recovery and keeps
both the carnitine and propionyl counts across all three locations.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_propionylcarnitine import ester
from runs.contributions.l06_scpx import propionyl
from runs.contributions.l08_cact_reverse import EsterReturn as CACT, carrier, carnitine, inner
from runs.contributions.l08_perox_crat import EsterReturn, PeroxisomalBuffer, active, local, coa, peroxisome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


lumen = cell.stock(peroxisome, "propionylcarnitine", U)
cyt = cell.stock(cytosol, "propionylcarnitine", U)
parts: tuple[Component, ...] = (
    PeroxisomalBuffer(enzyme=active, donor=propionyl, carnitine=local, ester=lumen,
                      free=coa).named("peroxisomal_c3_transfer"),
    EsterReturn(inside=lumen, outside=cyt, free_in=local,
                free_out=carnitine).named("peroxisomal_c3_exchange"),
    CACT(active=carrier, outer=inner, matrix=carnitine, acyl_c=ester,
         acyl_m=cyt).named("propionylcarnitine_entry"),
    CACT(active=carrier, outer=carnitine, matrix=inner, acyl_c=cyt,
         acyl_m=ester).named("propionylcarnitine_exit"),
    Access(pool=propionyl).named("peroxisomal_propionyl_access"),
    Access(pool=lumen).named("peroxisomal_propionylcarnitine_access"),
    Access(pool=cyt).named("cytosolic_propionylcarnitine_access"),
    Access(pool=ester).named("matrix_propionylcarnitine_access"),
)
start: dict[Stock, Quantity] = {lumen: 0 * U, cyt: 0 * U}
