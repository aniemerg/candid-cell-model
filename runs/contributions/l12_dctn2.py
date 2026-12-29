"""Q13561. PMC6457270 Fig 1c and PMID 25809162, mammalian
dynactin architecture. Resolve two p150, four p50 and two p24 per
shoulder plus one ACTB and eight Arp1 in the short filament. Represent
Arp1 and all capping and pointed-end partners as one matched set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l11_dynactin import dynactin
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class DynactinAssembly(Component):
    source = (
        "Assume two 1:2:1 shoulder halves per complex. Model stable "
        "assembly with 1 T encounter at unit stoichiometric inputs as "
        "for motor activation. Order is illustrative, with buffered "
        "actin nucleotide chemistry as in cortical growth. Use free "
        "beta-actin rather than extracting it from polymer."
    )
    p150: Stock = reads_amount(U)
    p50: Stock = reads_amount(U)
    p24: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=assembly * p150 * (p50 / 2) * p24,
                 per_cycle=[spend(1, p150), spend(2, p50), spend(1, p24), form(1, half)])
    finish = cycle(rate=assembly * (half / 2) * complement * actin,
                   per_cycle=[spend(2, half), spend(1, complement), spend(1, actin), form(1, ready)],
                   publish_extent=True)


p150, p50, p24, half, complement = (
    cell.stock(cytosol, name, U) for name in (
        "free_dctn1", "free_dctn2", "free_dctn3", "dynactin_half_shoulder",
        "dynactin_arp1_and_end_sets",
    )
)
parts: tuple[Component, ...] = (
    DynactinAssembly(p150=p150, p50=p50, p24=p24, half=half, complement=complement,
                     actin=actb_protein, ready=dynactin),
)
# Replace preassembled dynactin with matched sets. Compare BICD2
# arrival and cortical growth at varying p50. Count two p50 per half
# and four plus one ACTB per completed free or motor-bound complex.
start: dict[Stock, Quantity] = {s: 0 * U for s in (p150, p50, p24, half, complement)}
