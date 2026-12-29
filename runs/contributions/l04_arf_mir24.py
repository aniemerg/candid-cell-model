"""R-HSA-3209151, PMID 22336108. Transfer the human p14ARF
target relationship to an optional CDKN2A-expressing cohort. Assume
stable messages and exclusion of new starts during occupancy.
At equal p16 input and preloaded guide, vary p14 message. Follow
p16 occupancy and nuclear ARF supply to the SUMO allocation step.
Each occupied message holds one guide-loaded AGO2 and one TNRC6C.
l06_mir24 owns loading and guide turnover. Assume rapid nuclear
arrival on completion as for MECP2. Keep l09_arf loss and zero
background synthesis unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_mir24 as p16, l09_arf as nuclear, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArfTarget(Component):
    source = "Assume p16 kinetics at the shared UTR, 1 T capture at unit inputs and 1 T residence."
    loaded: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    repress = cycle(rate=capture * loaded * effector * message,
                    per_cycle=[move(1, message, bound), spend(1, loaded), spend(1, effector)])
    resume = cycle(rate=off * bound,
                   per_cycle=[move(1, bound, message), form(1, loaded), form(1, effector)])


message, bound, engaged = (
    cell.stock(cytosol, name, U) for name in
    ("p14arf_message", "p14arf_mir24_ago2_tnrc6c", "p14arf_engaged")
)
parts: tuple[Component, ...] = (
    ArfTarget(loaded=p16.loaded, effector=p16.risc.effector, message=message, bound=bound),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=nuclear.arf).named("translate_p14arf"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, bound, engaged)}
