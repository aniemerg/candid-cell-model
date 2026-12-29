"""At matched extracellular FN1 follow TGM2 capture and FBLN2
bridging of aggrecan aggregates. Count one fibronectin equivalent
and two fibulin-2 chains per bound unit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgm2 import free
from runs.contributions.l12_fbln2 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibulinTwoFn(MatrixContact):
    source = (
        "R-HSA-2537665 PMIDs 1400330 and 7500359. Select FBLN2 "
        "with one accessible FN1 contact per dimer. Assume permissive "
        "extracellular calcium and reversible occupancy excluding "
        "aggrecan capture and FN1 washout. Borrow l02_patj contact "
        "scale 1/(U T) and 2 T residence as for single aggrecan binding."
    )


bound = cell.stock(cytosol, "matrix_fbln2_dimer_fn1", U)
parts: tuple[Component, ...] = (
    Access(pool=dimer).named("matrix_fbln2_dimer_access"),
    FibulinTwoFn(receptor=dimer, matrix=free, bound=bound),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
