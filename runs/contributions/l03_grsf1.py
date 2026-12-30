"""Reactome R-HSA-9836993. Human mitochondria, doi:10.1038/s41467-018-05007-9.

GRSF1 opens G-quadruplex-forming noncoding RNA for SUV3 and PNPase.
Model a finite G-rich cohort separately from LRPPRC messages. Reserve
one degradosome during processing, reducing clearance of unprotected
templates. Assume GRSF1 leaves on handoff, no spontaneous unfolding
over the pulse and no direct interaction with translated templates.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l03_matrix_decay import enzyme
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class QuadruplexRemoval(Component):
    source = (
        "Assume single effective binding units and 1 T per step at "
        "unit pools, comparable to LRPPRC delivery. Assume protected "
        "bound proteins, buffered phosphate and ATP, and free exit "
        "limits twice the reference binding rates. Track whole RNA "
        "equivalents through digestion without inferring base content."
    )
    factor: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    complex_free: Stock = reads_amount(U)
    processing: Stock = reads_amount(U)
    digested: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    # R-HSA-9836998. Separate binding from opening. Assume ATP-independent
    # destabilization on the handoff timescale, with one in five bound
    # particles escaping before opening in the isolated competing exits.
    opening = parameter(1 / T, nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(captured, capacity=limit * captured, grant=proportional)
    access = share(factor, capacity=limit * factor, grant=proportional)
    availability = share(complex_free, capacity=limit * complex_free, grant=proportional)
    bind = cycle(
        rate=capture * factor * folded,
        per_cycle=[spend(1, factor), spend(1, folded), form(1, captured)], publish_extent=True,
    )
    unwind = cycle(
        rate=opening * captured,
        per_cycle=[spend(1, captured), form(1, opened)], publish_extent=True,
    )
    unbind = cycle(
        rate=escape * captured,
        per_cycle=[spend(1, captured), form(1, factor), form(1, folded)],
    )
    deliver = cycle(
        rate=transfer * opened * complex_free,
        per_cycle=[spend(1, opened), spend(1, complex_free), form(1, factor), form(1, processing)],
    )
    digest = cycle(
        rate=completion * processing,
        per_cycle=[spend(1, processing), form(1, complex_free), form(1, digested)],
        publish_extent=True,
    )


factor, folded, opened, processing, digested = (
    cell.stock(matrix, name, U) for name in (
        "free_grsf1", "g4_noncoding_rna", "grsf1_open_rna", "degradosome_on_g_rich_rna",
        "digested_g_rich_rna_equivalents",
    )
)
captured = cell.stock(matrix, "grsf1_bound_folded_rna", U)
removal = QuadruplexRemoval(factor=factor, folded=folded, captured=captured, opened=opened,
                            complex_free=enzyme, processing=processing, digested=digested)
parts: tuple[Component, ...] = (
    removal,
    synthesis(factor, 0.05 * U / T, source="Balance 1 U free GRSF1 with effective matrix delivery."),
    degradation(factor, 0.05 / T, source="Borrow 20 T lifetime from matrix degradosome."),
)
start: dict[Stock, Quantity] = {
    factor: 1 * U, folded: 0 * U, captured: 0 * U, opened: 0 * U, processing: 0 * U, digested: 0 * U,
}


# GRSF1 (UniProt Q12849, GO:0000962) supplies the matrix pool read by QuadruplexRemoval.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_grsf1 = measured_lifetime("GRSF1", factor)
parts = life_grsf1.renew(parts)
start.update(life_grsf1.start)
expression_birth = expression_sources.replace_supply(
    parts, "GRSF1", life_grsf1.arrival, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
