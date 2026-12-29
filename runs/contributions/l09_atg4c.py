"""Return one accessible LC3–PE per fused tracked carrier.

R03 Q96DT6 row 605425 IDA establishes protease activity. Liposome
assays with mammalian-cell-purified ATG4C (Mol Cell 2021, Fig 4e–f,
PII S109727652100215X) support membrane delipidation. Count only active
enzyme. Do not infer priming activity on soluble precursors from this.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_atg7 import lc3
from runs.contributions.l09_phagophore import outer, lipid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Delipidation(Component):
    source = (
        "Q96DT6 GO:0004197. Track only an outer-face lipid conjugate "
        "remaining accessible after fusion. Exclude inner-face material. "
        "Assume immediate PE reuse and a synthetic 1 T residence at 1 U "
        "active protease. Earlier cleavage and lipid trafficking unresolved."
    )
    enzyme: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = cycle(
        rate=activity * enzyme * conjugate,
        per_cycle=[spend(1, conjugate), form(1, soluble), form(1, membrane)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_atg4c", U)
recycle = Delipidation(enzyme=enzyme, conjugate=outer, soluble=lc3, membrane=lipid)
parts: tuple[Component, ...] = (
    recycle,
    synthesis(enzyme, 0.1 * U / T, source="Assume replacement at 1 U active protease."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T mean ATG7 free lifetime."),
)
# PE resides in available lipid, closed carriers or accessible conjugates.
# Returned LC3 requires another ATP-consuming ATG7 loading cycle.
start: dict[Stock, Quantity] = {enzyme: 1 * U}
