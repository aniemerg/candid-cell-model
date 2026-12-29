"""Reactome R-HSA-1602458. Compare gelatin turnover and free TIMP2
across plasminogen inputs for an optional extracellular proMMP10
cohort. One released prodomain set per newly active MMP10.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_mmp10 import active
from runs.contributions.l06_prommp1 import plasmin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StromelysinSupply(Component):
    source = (
        "PMID 15870107 human endothelial matrix context. Model net "
        "plasmin-dependent activation without assigning an elementary "
        "cut to plasmin or requiring pancreatic enzymes. Assume low "
        "occupancy and 2 T processing at unit plasmin as in the other "
        "stromelysin processing routes. Water and metals buffered."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pieces: Stock = reads_amount(U)
    processing = parameter(0.5 / (U * T), nonnegative=True)
    mature = cycle(rate=processing * enzyme * precursor,
                   per_cycle=[move(1, precursor, product), form(1, pieces)], publish_extent=True)


precursor = cell.stock(cytosol, "extracellular_pro_mmp10", U)
pieces = cell.stock(cytosol, "released_mmp10_prodomain_set", U)
parts: tuple[Component, ...] = (
    StromelysinSupply(enzyme=plasmin, precursor=precursor, product=active, pieces=pieces),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, pieces: 0 * U}
