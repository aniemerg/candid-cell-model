"""Q9NRG9 mitotic context only. PMID 26246606 reports interaction
with inactive Aurora A and pole recruitment in mitotic cells. Model
spatial retention, without assigning kinase activation to ALADIN.

Interpret the supplied mitotic AURKA pulse as inactive, accessible
kinase. Assume only free molecules can enter the existing FBXL7 and
APC routes during the short encounter. This accessibility assumption
is provisional. No nuclear transport of AURKA is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_fbxl7 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PoleRetention(Component):
    source = (
        "Assume one reversible pole-associated slot per available ALADIN. "
        "Use unit-input capture over 1 T and 2 T mean residence to allow "
        "release during the same turnover window. No synthesis in this "
        "closed mitotic ALADIN cohort."
    )
    aladin: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * aladin * kinase,
                 per_cycle=[move(1, kinase, localized), spend(1, aladin)], publish_extent=True)
    return_free = cycle(rate=release * localized,
                        per_cycle=[move(1, localized, kinase), form(1, aladin)], publish_extent=True)


aladin = cell.stock(cytosol, "mitotic_aladin", U)
localized = cell.stock(cytosol, "pole_aladin_aurka", U)
route = PoleRetention(aladin=aladin, kinase=client, localized=localized)
parts: tuple[Component, ...] = (route,)
# Count localized with free, tagged, occupied and processed AURKA.
start: dict[Stock, Quantity] = {aladin: 0 * U, localized: 0 * U}
