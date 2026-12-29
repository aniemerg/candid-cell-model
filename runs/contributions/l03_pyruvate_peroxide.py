"""R-HSA-9861595. PMID 30245009 Fig S2. Spontaneous oxidative
decarboxylation produces one acetate and one carbon dioxide
per cytosolic pyruvate and peroxide. Buffer product water.
No enzyme or direct acetyl-CoA generation in this reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l10_pyruvate import pyruvate


class OxidativeDecarboxylation(Component):
    source = (
        "Cell-free k = 0.19 ± 0.05 per mM per min. For this "
        "well-mixed comparison assume 0.1 mM/U and 10 min/T, "
        "giving 0.19/(U T). No metal enhancement. Use dilute "
        "peroxide pulses only. Absolute cytosolic scale unknown."
    )
    substrate: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    reaction = parameter(0.19 / (U * T), nonnegative=True)
    convert = cycle(rate=reaction * substrate * oxidant,
                    per_cycle=[move(1, substrate, product), spend(1, oxidant), form(1, co2)],
                    publish_extent=True)


# At fixed pyruvate vary PRDX1. Compare ACSS2 substrate supply
# with LDH flux. Three pyruvate carbons leave as two plus one.
parts: tuple[Component, ...] = (
    OxidativeDecarboxylation(substrate=pyruvate, oxidant=cytosolic, product=acetate, co2=gas),
)
start: dict[Stock, Quantity] = {}
