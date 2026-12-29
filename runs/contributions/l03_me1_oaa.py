"""R-HSA-9861660, P48163, PMID 7757881. Select Mg-replete
cytosolic ME1 tetramer. Direct oxaloacetate entry bypasses
malate oxidation. Decarboxylation alone transfers no hydride.
Buffer protons and assume permissive nucleotide occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_acly import oaa
from runs.contributions.l10_me1 import active, gas, malate_c, pyruvate


class Me1KetoRoute(Component):
    source = (
        "Give malate priority with measured apparent Km 271 µM "
        "at 100 µM/U as in l10_me1. Borrow its 1/T turnover and "
        "2.71 U half-response as provisional OAA scales. Use only "
        "the fraction outside malate saturation so combined demand "
        "cannot exceed the existing ME1 ceiling. No competitive "
        "inhibition of the principal malate route in this limit."
    )
    enzyme: Stock = reads_amount(U)
    preferred: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = enzyme * (2.71 * U) / (2.71 * U + preferred)
    convert = cycle(rate=turnover * _available * keto / (2.71 * U + keto),
                    per_cycle=[spend(1, keto), form(1, product), form(1, carbon)], publish_extent=True)


# At equal ACLY input compare PCK1 output as malate varies.
# One C4 yields one C3 plus one CO2 without changing NADPH.
parts: tuple[Component, ...] = (
    Me1KetoRoute(enzyme=active, preferred=malate_c, keto=oaa, product=pyruvate, carbon=gas),
)
start: dict[Stock, Quantity] = {}
