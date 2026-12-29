"""R-HSA-5666001. Favor resolved G-actin contacts over assuming
PFN2 stays bound. PMIDs 21673315 and 21964294, mammalian RPEL
structures and NLS masking. Existing PFN2:ACTB dissociation supplies
free monomers. Compare nuclear MKL1 and EVL extension as PFN2 varies.
Count one MKL1 per state with one, three or five cytoplasmic ACTB.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dia_evl import retained
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class RpelFilling(Component):
    source = (
        "Assume paired occupancy increments, hiding intervening two "
        "and four actin states. Match existing 1 T unit encounters "
        "and 2 T residence. Return to the singly occupied intermediate "
        "before full dissociation and nuclear entry."
    )
    actin: Stock = reads_amount(U)
    lower: Stock = reads_amount(U)
    higher: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    fill = cycle(rate=on * lower * actin * actin,
                 per_cycle=[move(1, lower, higher), spend(2, actin)], publish_extent=True)
    empty = cycle(rate=off * higher, per_cycle=[move(1, higher, lower), form(2, actin)])


core = cell.stock(cytosol, "mkl1_three_actb", U)
full = cell.stock(cytosol, "mkl1_five_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=retained).named("mkl1_first_actin_access"),
    Access(pool=core).named("mkl1_core_access"),
    RpelFilling(actin=actb_protein, lower=retained, higher=core).named("mkl1_core_filling"),
    RpelFilling(actin=actb_protein, lower=core, higher=full).named("mkl1_terminal_filling"),
)
start: dict[Stock, Quantity] = {core: 0 * U, full: 0 * U}
