"""R-HSA-372449, PMIDs 4719206 and 4716993. Test mammalian
tricarboxylate carrier PEP transport in the human matrix using
malate as the exchangeable anion. Carrier assignment and relative
activity are uncertain. Select the outward pulse with a cytosolic
PEP sink. Omit reverse flux outside this directional comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pck2 import pep as source_pep
from runs.contributions.l03_slc25a1 import active, malate_c, malate_m
from runs.contributions.l10_pyruvate import pep
from runs.contributions.l09_turnover import Access


class PepExchange(Component):
    source = (
        "One PEP and one buffered proton outward against one "
        "malate inward. Match the dilute citrate export slope and "
        "use rapid outer membrane transit at fixed pH. No net "
        "electrical charge or ATP transfer assigned."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    k = parameter(0.5 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=k * carrier * inside * counter,
                     per_cycle=[move(1, inside, outside), move(1, counter, returned)],
                     publish_extent=True)


parts: tuple[Component, ...] = (
    PepExchange(carrier=active, inside=source_pep, outside=pep, counter=malate_c, returned=malate_m),
    Access(pool=source_pep).named("pck2_pep_access"),
)
# At fixed matrix GTP and low initial cytosolic PEP compare malate
# supply. One C3 leaves the PCK2 reverse reaction for pyruvate kinase
# per C4 returned to MDH2. The same malate cannot export citrate.
start: dict[Stock, Quantity] = {}
