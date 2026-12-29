"""Conditional ER steroid cohort uses the same NAD pair as LDH-4.

Preload pregnenolone and compare enzyme turnover on and off. Each C21
unit remains accounted for in substrate plus product, and each completed
conversion shifts one NAD+ into NADH before other redox reactions.
No circulating pool, endocrine output or tissue abundance is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SteroidConversion(Component):
    source = (
        "R03 P26439 rows 220305, 220310 and 220323 (IDA). PMID 239964, "
        "human tissue enzyme preparation, reports isomerization was not "
        "rate limiting. Pool oxidation and immediate isomerization into "
        "one forward conversion without claiming isoform-specific rates "
        "from that preparation. Assume ER-associated HSD3B2 accesses "
        "cytosolic NAD+ and buffered protons. Match the illustrative "
        "0.5/T LDH-4 reduction hazard at unit cofactor and enzyme."
    )
    active: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * active * precursor * oxidized,
        per_cycle=[move(1, precursor, product), move(1, oxidized, reduced)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "er_active_hsd3b2", U)
precursor = cell.stock(cytosol, "pregnenolone", U)
product = cell.stock(cytosol, "progesterone", U)
reaction = SteroidConversion(
    active=enzyme, precursor=precursor, product=product, oxidized=nad, reduced=nadh,
)
supply = synthesis(enzyme, 0.05 * U / T, source="Assume insertion balances loss at 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Borrow LDH-4 20 T mean lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, precursor: 0 * U, product: 0 * U}
