"""Q9HBH1 RHEA:24420, PMID 19236878. Interpret the generic MRPS10
product cohort as accessible chains retaining N-formylmethionine.
Count one peptide unit per chain including the initiator formyl group.
Specific named membrane subunits have separate processing histories.
Buffer water and ions. Assume rapid net formate exit for this tracer,
joining cytosolic sterol and methionine salvage contributions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l03_mrps10 import peptide
from runs.contributions.l05_lss import formate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Deformylation(Component):
    source = (
        "Q9HBH1. Treat metal loading as part of mature enzyme supply. "
        "Assume 1 T processing at unit active PDF, comparable to "
        "translation at initial material, and 0.5 T formate residence."
    )
    active: Stock = reads_amount(U)
    chains: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    exit_rate = parameter(2 / T, nonnegative=True)
    cleave = cycle(rate=activity * active * chains,
                   per_cycle=[move(1, chains, processed), form(1, carbon)], publish_extent=True)
    export = flow(source=carbon, target=outside, rate=exit_rate * carbon, publish_total=True)


active = cell.stock(matrix, "metal_loaded_pdf", U)
processed = cell.stock(matrix, "deformylated_matrix_translation_products", U)
carbon = cell.stock(matrix, "formate", U)
parts: tuple[Component, ...] = (
    Deformylation(active=active, chains=peptide, processed=processed, carbon=carbon, outside=formate),
    synthesis(active, 0.1 * U / T, source="Assume unit steady competent PDF."),
    degradation(active, 0.1 / T, source="Borrow 10 T free ICT1 lifetime."),
)
# At equal translation compare remaining formylated chains. Processed
# chains equal matrix formate plus cumulative export for an empty start.
start: dict[Stock, Quantity] = {active: 1 * U, processed: 0 * U, carbon: 0 * U}
