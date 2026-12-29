"""P24752 RHEA:21036, thiolytic direction of mitochondrial ACAT1.

PMID 17371050, human T2. At 25 degrees C the reported apparent Km for
acetoacetyl-CoA is 4 micromolar with 40 mM KCl and 8 micromolar with
40 mM NaCl. Compare alternative buffered assay contexts by borrowing
the twofold ratio only. Neither concentration is a matrix estimate.
Assume a ketone-use pulse with downstream citrate demand, with separate
condensation. An optional OXCT2 source retains its own tissue gate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l10_oxct2 import acetoacetyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcetoacetylThiolysis(Component):
    source = (
        "Assume independent substrate saturation, each midpoint 1 U "
        "for the KCl reference. Set salt_factor to 2 for the NaCl "
        "affinity comparison with fixed turnover. Use 1/T maximal "
        "turnover per active tetramer, giving 0.5 U/T acetyl-CoA at "
        "unit inputs for the reference, on the citrate supply scale."
    )
    tetramer: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    branched: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    salt_factor = parameter(1.0, within=(1, 2))
    turnover = parameter(1 / T, nonnegative=True)
    cleavage = cycle(
        rate=turnover * tetramer * keto / (salt_factor * (1 * U) + keto + branched) * free / (1 * U + free),
        per_cycle=[spend(1, keto), spend(1, free), form(2, acetyl)], publish_extent=True,
    )


active = cell.stock(matrix, "active_acat1_tetramer", U)
branched = cell.stock(matrix, "2_methylacetoacetyl_coa", U)
reaction = AcetoacetylThiolysis(tetramer=active, keto=acetoacetyl, branched=branched, free=coa, acetyl=acetyl_coa)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Balance unit import and tetramer assembly."),
    degradation(active, 0.05 / T, source="Borrow matrix ACSS1 lifetime of 20 T."),
)
# One substrate-bound and one free CoA become two acetyl-bound CoA.
start: dict[Stock, Quantity] = {active: 1 * U, branched: 0 * U}
