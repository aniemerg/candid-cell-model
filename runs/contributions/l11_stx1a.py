"""Optional terminal Munc18-1 route alongside spontaneous SNARE assembly.

With matched KIF1A delivery compare STON2 fusion and amisyn capture
as mature SNAP25 arrives. Include one VAMP2, syntaxin and Munc18 in
each template. Only completed bundles include acylated SNAP25.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_zdhhc17 import assembled, available, syntaxin, terminal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Templating(Component):
    source = (
        "Q16623 PMID 30540253 single-molecule SNARE assembly. Model "
        "the neuronal syntaxin pool as STX1A. Lump Munc13-assisted "
        "opening and juxtaposition with VAMP2. Allow reversible arrest "
        "until SNAP25 joins and assume Munc18 release at zippering. "
        "Borrow amisyn 1/T capture at unit partners and 0.5/T escape. "
        "Assume twice that capture rate for prealigned zippering."
    )
    sm: Stock = reads_amount(U)
    stx: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    snap: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    completion = parameter(2 / (U * T), nonnegative=True)
    align = cycle(rate=binding * sm * stx * vamp,
                  per_cycle=[move(1, sm, template), spend(1, stx), spend(1, vamp)])
    dissociate = cycle(rate=escape * template,
                       per_cycle=[move(1, template, sm), form(1, stx), form(1, vamp)])
    finish = cycle(rate=completion * template * snap,
                   per_cycle=[move(1, template, sm), move(1, snap, bundle)], publish_extent=True)


sm = cell.stock(cytosol, "terminal_munc18_1", U)
template = cell.stock(cytosol, "munc18_1_stx1a_vamp2", U)
parts: tuple[Component, ...] = (
    Access(pool=sm).named("terminal_munc18_access"),
    Access(pool=template).named("stx1a_template_access"),
    Templating(sm=sm, stx=syntaxin, vamp=terminal, template=template, snap=available, bundle=assembled),
    synthesis(sm, 0 * U / T, source="Optional neuronal terminal supply."),
    degradation(sm, 0.05 / T, source="Assume 20 T free lifetime as for ZDHHC17."),
)
start: dict[Stock, Quantity] = {sm: 0 * U, template: 0 * U}
