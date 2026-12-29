"""Weak soluble SSH3L return route for Ser3-phosphorylated cofilin.

Q8TE77. PMID 14531860 reports weak phosphocofilin hydrolysis by SSH3L
in cell-free assays and lower activity in cultured cells than SSH1L
and SSH2L. Use that specific Ser substrate over generic Tyr annotation.
At equal initial phosphocofilin compare SSH2 flux with and without an
SSH3L pulse before filament assembly. Preserve total cofilin and release
one phosphate per mark removed. SSH2 owns shared substrate access.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_tesk1 import cofilin, marked
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SSH3L(Component):
    source = (
        "PMID 14531860. Assume soluble, accessible SSH3L at one tenth "
        "the SSH2 activated rate scale, with buffered water. Magnitude "
        "illustrative. No explicit tail regulation."
    )
    enzyme: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    strip = cycle(rate=activity * enzyme * phosphorylated,
                  per_cycle=[move(1, phosphorylated, free), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ssh3l", U)
parts: tuple[Component, ...] = (
    SSH3L(enzyme=active, phosphorylated=marked, free=cofilin, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional active SSH3L pulse."),
    degradation(active, 0.05 / T, source="Borrow soluble SSH2 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
