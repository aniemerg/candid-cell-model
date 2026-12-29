"""Return inactive ERK2 to MEK1 and phosphate to cytosolic GAPDH.

R03 Q16829 IDA 452339 and 452341 (PMID 9788880). PMID 33865857 human
cell study motivates ERK2 as substrate. Human MAP2K1 UniProt Q02750
supports phosphorylation of both activation-loop sites. Collapse both
steps in each direction. Do not infer a concerted reaction. Assume the
cytosolic pool remains accessible throughout, with no nuclear transit.

Vary DUSP7 at equal initial active ERK2. One complete cycle hydrolyzes
two ATP equivalents and changes neither total ERK2 nor total adenylates.
ATP use is charged only to MEK1. Follow phosphate availability to GAPDH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ERK2Turnover(Component):
    source = (
        "Assume 2 T residence in either state at unit enzyme and ATP. "
        "First order in ATP as a lumped low-donor approximation. Hold "
        "ERK2 total fixed during this pulse, ignoring new expression."
    )
    phosphatase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = parameter(0.5 / (U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    reset = cycle(
        rate=hydrolysis * phosphatase * active,
        per_cycle=[move(1, active, inactive), form(2, pi)], publish_extent=True,
    )
    restore = cycle(
        rate=transfer * kinase * inactive * atp,
        per_cycle=[move(1, inactive, active), move(2, atp, adp)], publish_extent=True,
    )


dusp7 = cell.stock(cytosol, "active_dusp7", U)
mek1 = cell.stock(cytosol, "active_mek1", U)
erk2 = cell.stock(cytosol, "unphosphorylated_erk2", U)
active = cell.stock(cytosol, "doubly_phosphorylated_erk2", U)
turnover = ERK2Turnover(
    phosphatase=dusp7, kinase=mek1, inactive=erk2, active=active, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    turnover,
    *(part for enzyme in (dusp7, mek1) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced production including activation."),
        degradation(enzyme, 0.05 / T, source="Assume mean lifetime 20 T, longer than cycling."),
    )),
)
# Synthetic fully activated pulse of one tenth of the initial cytosolic ATP count.
start: dict[Stock, Quantity] = {dusp7: 1 * U, mek1: 1 * U, erk2: 0 * U, active: 0.1 * U}
