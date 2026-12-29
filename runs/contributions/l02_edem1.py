"""Q92611. Does M7 isomer choice delay lectin access?

PMID 34698634 reports M7A and M7C from purified EDEM3 and similar
behavior for EDEM1 with less production of M6/M5. Select a separate
M7C outcome of the shared M8B pulse. Keep M7A in l02_man1b1 and
preserve the existing UGGT1 option. Require another cut before
access to the M6 lectin route. Do not presume every native substrate
follows this branch. ER lumen indexed by cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_man1b1 import MannoseCut, er_sugar, returned
from runs.contributions.l02_os9 import GlycanAccess
from runs.contributions.l10_edem3 import m6, one, three
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DelayedDeterminant(Component):
    source = (
        "Use a minority 0.2/(U T) capture branch relative to the "
        "unit M7A pathway. Reserve active EDEM1 for an assumed 1 T. "
        "Allow EDEM3 to complete trimming after release. No claim "
        "of obligatory collaboration. Buffered luminal water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(0.2 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=binding * enzyme * substrate,
                   per_cycle=[move(1, substrate, held), spend(1, enzyme)])
    trim = cycle(rate=turnover * held,
                 per_cycle=[move(1, held, product), form(1, released), form(1, enzyme)], publish_extent=True)


held = cell.stock(cytosol, "er_edem1_m8b", U)
m7c = cell.stock(cytosol, "er_m7c_non_native", U)
parts: tuple[Component, ...] = (
    GlycanAccess(client=one).named("edem1_free_sites"),
    DelayedDeterminant(enzyme=one, substrate=returned, held=held, product=m7c, released=er_sugar),
    MannoseCut(enzyme=three, substrate=m7c, product=m6, mannose=er_sugar).named("edem3_m7c_cut"),
)
# Compare OS9 versus UGGT1 capture across EDEM3 supplies. Count
# eight mannoses in held plus one EDEM1, seven in released M7C,
# six in M6 and two free per completed branch.
start: dict[Stock, Quantity] = {held: 0 * U, m7c: 0 * U}
