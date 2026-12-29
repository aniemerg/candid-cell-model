"""MAR04726. Compare NUDT7 phosphopantetheine production and
ACADS use of C6 after peroxisomal hexanoyl-CoA input. Retain
matrix SLC25A20. Peroxisomal ester exchange is effective as in
l08_perox_crat. Count each C6 in ester, phosphopantetheine or
acyl-CoA form until shortening. Net transfer exchanges one matrix
CoA for one peroxisomal free CoA through the two transferases.

PMC9898754 Table 1 recombinant human acyltransferases. Extrapolate
CROT medium-chain specificity to C6, matrix CRAT as in C8 recovery.
Use dilute transfer in both compartments with symmetric assumed
1/(U² T) coefficients. Counterexchange as for C4.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_nudt7 import donor
from runs.contributions.l07_crat import CarnitineBuffer, active as crat, coa as matrix_coa
from runs.contributions.l09_echs1 import shortened
from runs.contributions.l10_crot import active as crot
from runs.contributions.l08_cact_reverse import EsterReturn as CACT, carrier, carnitine, inner
from runs.contributions.l08_perox_crat import EsterReturn, local, coa, peroxisome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


ester = cell.stock(matrix, "hexanoylcarnitine", U)
lumen = cell.stock(peroxisome, "hexanoylcarnitine", U)
cyt = cell.stock(cytosol, "hexanoylcarnitine", U)
parts: tuple[Component, ...] = (
    CarnitineBuffer(enzyme=crot, donor=donor, carnitine=local, ester=lumen,
                    free=coa).named("peroxisomal_c6_transfer"),
    CarnitineBuffer(enzyme=crat, donor=shortened, carnitine=inner, ester=ester,
                    free=matrix_coa).named("matrix_c6_transfer"),
    Access(pool=donor).named("peroxisomal_hexanoyl_access"),
    EsterReturn(inside=lumen, outside=cyt, free_in=local,
                free_out=carnitine).named("peroxisomal_c6_exchange"),
    CACT(active=carrier, outer=inner, matrix=carnitine, acyl_c=ester,
         acyl_m=cyt).named("hexanoylcarnitine_entry"),
    CACT(active=carrier, outer=carnitine, matrix=inner, acyl_c=cyt,
         acyl_m=ester).named("hexanoylcarnitine_exit"),
    Access(pool=lumen).named("peroxisomal_hexanoylcarnitine_access"),
    Access(pool=cyt).named("cytosolic_hexanoylcarnitine_access"),
    Access(pool=ester).named("matrix_hexanoylcarnitine_access"),
)
start: dict[Stock, Quantity] = {ester: 0 * U, lumen: 0 * U, cyt: 0 * U}
