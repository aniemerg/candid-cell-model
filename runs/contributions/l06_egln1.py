"""Compare VHL-Elongin availability at equal HIF2A pulse and varying
oxygen. Each occupied complex holds one hydroxylated target and one
VHL-Elongin B/C. Recognition does not imply degradation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_bbox1 import keto, gas, succinate
from runs.contributions.l09_pias4 import bound
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HydroxylRecognition(Component):
    source = (
        "Q9GZT9 RHEA:48400, PMIDs 25129147 and 11595184. Count one "
        "VHL-recognized proline in a nuclear HIF2A pulse and active "
        "iron-loaded EGLN1. Rapid exchange with cytosolic cosubstrates. "
        "Reported 1.3 micromolar 2-oxoglutarate and 70 nanomolar HIF2A "
        "Km values refer to different substrates in enzyme assays. "
        "Use illustrative 1 U half scales, no variant-specific rates. "
        "Assume 0.25/T turnover at unit inputs, 1 T docking at unit "
        "partner, 1 T dwell and two unit requests/T including B/C release. "
        "No CUL2, ubiquitin or proteolysis in this binding comparison."
    )
    enzyme: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    hydroxyl: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(receptor, capacity=ceiling * receptor, grant=proportional)
    hydroxylate = cycle(
        rate=turnover * enzyme * (target / (target + 1 * U)) * (keto / (keto + 1 * U))
             * (oxygen / (oxygen + 1 * U)),
        per_cycle=[move(1, target, hydroxyl), move(1, keto, succinate), spend(1, oxygen),
                   form(1, gas)], publish_extent=True,
    )
    bind = cycle(rate=association * receptor * hydroxyl,
                 per_cycle=[move(1, receptor, complex_), spend(1, hydroxyl)])
    detach = cycle(rate=release * complex_,
                   per_cycle=[move(1, complex_, receptor), form(1, hydroxyl)])


active = cell.stock(nucleus, "active_egln1", U)
target = cell.stock(nucleus, "hif2a", U)
marked = cell.stock(nucleus, "hydroxylated_hif2a", U)
occupied = cell.stock(nucleus, "hif2a_vhl_elongin_bc", U)
route = HydroxylRecognition(enzyme=active, target=target, hydroxyl=marked, oxygen=oxygen,
                           keto=keto, succinate=succinate, gas=gas, receptor=bound, complex_=occupied)
supply = synthesis(active, 0.05 * U / T, source="Assume steady nuclear supply at 1 U.")
loss = degradation(active, 0.05 / T, source="Illustrative 20 T catalytic lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, target: 0 * U, marked: 0 * U, occupied: 0 * U}
