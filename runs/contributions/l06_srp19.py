"""Compare ER targeting at matched RNA scaffold and SRP54 supply.
Count each scaffold once through both assembly intermediates and all
downstream SRP states. No extra GTP debit before l06_srp68 loading.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l06_srp68 import available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SrpCompletion(Component):
    source = (
        "P09132 PMID 17154533 compartmentalized SRP assembly supports "
        "SRP19 before SRP54. Assume one 7SL scaffold carrying SRP9/14 "
        "and SRP68/72, one SRP19 and one late SRP54. Closed subunit "
        "pulse. Assume 1/(U T) assembly and 1/T net export with ample "
        "transport machinery. Exclude premature cytosolic encounters."
    )
    early: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    prepare = cycle(rate=binding * early * scaffold,
                    per_cycle=[move(1, scaffold, assembled), spend(1, early)])
    export = flow(source=assembled, target=exported, rate=transit * assembled)
    finish = cycle(rate=binding * late * exported,
                   per_cycle=[move(1, exported, complete), spend(1, late)], publish_extent=True)


srp19 = cell.stock(nucleus, "free_srp19", U)
scaffold = cell.stock(nucleus, "7sl_srp9_14_68_72", U)
assembled = cell.stock(nucleus, "srp_before_srp54", U)
exported = cell.stock(cytosol, "srp_before_srp54", U)
srp54 = cell.stock(cytosol, "free_srp54", U)
parts: tuple[Component, ...] = (
    SrpCompletion(early=srp19, scaffold=scaffold, assembled=assembled, exported=exported,
                  late=srp54, complete=available),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (srp19, scaffold, assembled, exported, srp54)}
