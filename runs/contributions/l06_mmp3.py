"""R-HSA-1604731. Vary the initial clipped stromelysin cohort
and compare free MMP3 available to fibrillin, proMMP7 and intermediate
MMP9. Count two chains per encounter and one final prodomain fragment
per mature enzyme supplied. Intact proenzyme cannot enter directly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_mmp3 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StromelysinEncounter(Component):
    source = (
        "PMIDs 2383557 and 1783204. Human MMP3 maturation proceeds "
        "by bimolecular processing of intermediates. Assume one chain "
        "acts as enzyme and returns unconverted. Correct the encounter "
        "rate for unordered pairs. Use unit binding scale, 1 T productive "
        "dwell, buffered zinc and water. No sustained dimer implied."
    )
    precursor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    piece: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    meet = cycle(rate=binding * precursor * precursor / 2,
                 per_cycle=[spend(2, precursor), form(1, pair)])
    cleave = cycle(rate=turnover * pair,
                   per_cycle=[move(1, pair, product), form(1, precursor), form(1, piece)],
                   publish_extent=True)


intermediate, held, piece = (cell.stock(cytosol, name, U) for name in (
    "extracellular_intermediate_mmp3", "mmp3_intermediate_pair", "mmp3_final_prodomain",
))
parts: tuple[Component, ...] = (
    StromelysinEncounter(precursor=intermediate, pair=held, product=active, piece=piece),
)
start: dict[Stock, Quantity] = {intermediate: 0 * U, held: 0 * U, piece: 0 * U}
