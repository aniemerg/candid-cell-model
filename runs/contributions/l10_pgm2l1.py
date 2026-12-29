"""PGM2L1 links the GAPDH product to PGM1 priming.

Q6PCE3 RHEA:16769, PMID 17804405. Human glucose 1,6-bisphosphate
synthase activity with glucose 1-phosphate Km 0.32 mM, or 3.2 U at
the PGM1 100 µM/U scale. The 1.45 µmol/min/mg specific Vmax is not
a rate per model enzyme U. Donating the C1 phosphate of 1,3-BPG
bypasses PGK1 ATP formation but preserves the 3-PG output.
UniProt P36871 supports Ser117 priming yielding G6P. Only a separately
provided dephosphorylated cohort is recruited. Existing primed PGM1
supply and loss continue unchanged. Include the new enzyme phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_gapdh import bpg, pg3
from runs.contributions.l10_pgm1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlucoseBisphosphateSupply(Component):
    source = (
        "Assume independent saturation and 1 U 1,3-BPG midpoint, "
        "1/T maximum as for PGM1, followed by low-load phosphate "
        "transfer with 1 T delay at unit unprimed PGM1 and excess Mg."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    unprimed: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    produce = cycle(
        rate=turnover * enzyme * sugar / (3.2 * U + sugar) * donor / (1 * U + donor),
        per_cycle=[move(1, sugar, intermediate), move(1, donor, spent)],
        publish_extent=True,
    )
    prime = cycle(
        rate=transfer * unprimed * intermediate,
        per_cycle=[move(1, unprimed, primed), move(1, intermediate, product)],
        publish_extent=True,
    )


pgm2l1 = cell.stock(cytosol, "active_pgm2l1", U)
glc16 = cell.stock(cytosol, "glucose_1_6_bisphosphate", U)
unprimed = cell.stock(cytosol, "unprimed_pgm1", U)
reaction = GlucoseBisphosphateSupply(
    enzyme=pgm2l1, donor=bpg, spent=pg3, sugar=g1p, intermediate=glc16,
    unprimed=unprimed, primed=active, product=g6p,
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=bpg).named("bpg13_access"),
    synthesis(pgm2l1, 0.05 * U / T, source="Assume steady 1 U delivery as for PGM1."),
    degradation(pgm2l1, 0.05 / T, source="Borrow PGM1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {pgm2l1: 1 * U, glc16: 0 * U, unprimed: 0 * U}
