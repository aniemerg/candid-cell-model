"""MAR00484. Compete with GPAT4 for glycerol-3-P at matched
PCYT2 and CTP. Hydrolysis returns the original glycerol phosphate
plus CMP for CMPK1. One complete turn converts CTP to CMP and PPi.
Assume cytosolic access to PCYT2 product, no Golgi transport.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l03_slc25a36 import cmp_c
from runs.contributions.l05_adprm import active, adpr
from runs.contributions.l12_sgpl1 import pcyt2, ctp, ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlycerolActivation(Component):
    source = (
        "PMC9223686 Table 2 human PCYT2 isoforms, approximate "
        "CDP-Gro/CDP-Etn efficiency ratio 0.02. Scale the dilute "
        "l12_sgpl1 coefficient at equal headgroup units. ADPRM "
        "Q3LIE5 RHEA:21693, assume ADP-ribose-like 0.5 U half "
        "point and 1/T limit for residual sites at trace CDP-Gro. "
        "Water and protons buffered."
    )
    transferase: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activation = parameter(0.02 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=activation * transferase * substrate * donor,
                    per_cycle=[move(1, substrate, bound), spend(1, donor), form(1, ppi)],
                    publish_extent=True)
    release = cycle(rate=turnover * hydrolase * bound / (0.5 * U + competitor + bound),
                    per_cycle=[move(1, bound, substrate), form(1, cmp)], publish_extent=True)


cdp_gro = cell.stock(cytosol, "cdp_glycerol", U)
parts: tuple[Component, ...] = (
    GlycerolActivation(transferase=pcyt2, hydrolase=active, substrate=glycerol3p, donor=ctp,
                       bound=cdp_gro, competitor=adpr, cmp=cmp_c, ppi=ppi),
)
start: dict[Stock, Quantity] = {cdp_gro: 0 * U}
