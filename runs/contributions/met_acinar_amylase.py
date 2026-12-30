"""Secreted alpha-amylase feeds chain-resolved brush-border digestion.

P0DUB6, PMID 12527308 and P04746, PMID 10769135. Human GO:0004556
activities support internal alpha-1,4 hydrolysis. AMY1A represents
one aggregate salivary population. Do not multiply by the number
of annotated salivary genes. VAMP8 fusion already releases a finite
salivary stock. Count one accessible active equivalent per released
granule equivalent, absorbing enzyme amount and survival into its
turnover. Include no further salivary synthesis. Keep pancreatic
AMY2A separate and conditional on an initial secreted enzyme cohort.

Assume a common digestive aliquot after delivery, permissive ions
and pH, and an initial chain-length comparison. No transit between
glands or change of pH is resolved. Restrict the illustrated salivary
cleavage to six-residue chains and the pancreatic cleavage to seven.
This assignment isolates pathways without inferring enzyme-specific
chain preference. The chosen splits, 2 + 4 and 3 + 4, are illustrative.
Weight each free chain by its length for glucose residue balance.
No glucose is released by these internal cuts. MGAM can remove
terminal glucose from either substrate or product, feeding SGLT1.

Assume 1 U common apparent midpoint and 0.05/T free luminal
clearance. Turnover in 1/T is per active equivalent. Values are
conditional comparisons, distinct from measured digestive rates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_mgam import chains
from runs.contributions.l11_vamp8 import outside as salivary
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndoAmylolysis(Component):
    source = (
        "GO:0004556. Illustrative soluble linear substrate cohorts. "
        "Hydrolysis uses buffered water and preserves every glucose residue."
    )
    saliva: Stock = reads_amount(U)
    pancreas: Stock = reads_amount(U)
    s6: Stock = reads_amount(U)
    s7: Stock = reads_amount(U)
    s2: Stock = reads_amount(U)
    s4: Stock = reads_amount(U)
    s3: Stock = reads_amount(U)
    saliva_rate = parameter(0.5 / T, nonnegative=True)
    pancreas_rate = parameter(1 / T, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    split_six = cycle(
        rate=saliva_rate * saliva * s6 / (midpoint + s6),
        per_cycle=[spend(1, s6), form(1, s2), form(1, s4)],
        publish_extent=True,
    )
    split_seven = cycle(
        rate=pancreas_rate * pancreas * s7 / (midpoint + s7),
        per_cycle=[spend(1, s7), form(1, s3), form(1, s4)],
        publish_extent=True,
    )


pancreatic = cell.stock(cytosol, "outside_pancreatic_amy2a", U)
parts: tuple[Component, ...] = (
    EndoAmylolysis(
        saliva=salivary, pancreas=pancreatic, s6=chains["s6"], s7=chains["s7"],
        s2=chains["s2"], s4=chains["s4"], s3=chains["s3"],
    ).named("met_digestive_amylase"),
    synthesis(pancreatic, 0 * U / T, source="Conditional extracellular pancreatic input only."),
    degradation(pancreatic, 0.05 / T, source="Assumed clearance of active pancreatic enzyme."),
    degradation(salivary, 0.05 / T, source="Assumed loss after VAMP8-dependent release."),
)
start: dict[Stock, Quantity] = {pancreatic: 0 * U}
