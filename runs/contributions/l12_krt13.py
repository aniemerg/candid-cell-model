"""R-HSA-6806613, PMID 17521629. Select a noncornified K4/K13
mucosal pulse (NCBI Gene 3851). Use eight tetramers per unit length,
then lateral packing complete and end-to-end incorporation implicit
in exposure. Each unit contains sixteen chains of each type. The
eight contact equivalents are capacity, not additional filament mass.

At matched K4 vary K13 and compare periplakin retention. Sum each
free chain with pair, twice tetramer and sixteen times both particle
and incorporated units. Omit other keratin pulses for this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MucosalPacking(Component):
    source = (
        "Borrow K1/K10 1/(U T) pairing and unordered 0.5/(U T) "
        "tetramerization. Coarse-grain eight-tetramer packing at "
        "1/T fractional consumption and deposition at 1/T with "
        "permissive filament ends. Continuous equivalents."
    )
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    incorporated: Stock = reads_amount(U)
    contacts: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    alignment = parameter(0.5 / (U * T), nonnegative=True)
    lateral = parameter(0.125 / T, nonnegative=True)
    extension = parameter(1 / T, nonnegative=True)
    join = cycle(rate=pairing * one * two,
                 per_cycle=[move(1, one, pair), spend(1, two)])
    align = cycle(rate=alignment * pair * pair,
                  per_cycle=[spend(2, pair), form(1, tetramer)])
    pack = cycle(rate=lateral * tetramer,
                 per_cycle=[spend(8, tetramer), form(1, particle)], publish_extent=True)
    expose = cycle(rate=extension * particle,
                   per_cycle=[move(1, particle, incorporated), form(8, contacts)])


k13, k4, pair, tetramer, particle, incorporated = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("krt13_free", "krt4_free", "k4_k13_pair", "k4_k13_tetramer", "k4_k13_ulf", "packed_k4_k13_units")
)
parts: tuple[Component, ...] = (
    MucosalPacking(one=k13, two=k4, pair=pair, tetramer=tetramer,
                   particle=particle, incorporated=incorporated, contacts=accessible),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
