"""Intestinal brush border. One MGAM molecule contributes one site
of each type. Each site partitions among soluble linear substrates.
With transport off, free glucose plus the length-weighted chain count
is conserved. With uptake on, include SGLT1 and shared GLUT extents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_si import glucose
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MaltaseDomain(Component):
    source = (
        "O43451 RHEA:29643 PMID 22058037 human recombinant MGAM "
        "domains. Transfer apparent Km from separate maltooligosaccharide "
        "assays at 1 mM/U like l10_si. Assume independent domains with "
        "alternative substrates competing at each. Use common illustrative "
        "1/T turnover as in SI. Water buffered and product inhibition "
        "ignored over initial uptake. Pool glucose anomers."
    )
    enzyme: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    s2: Stock = reads_amount(U)
    s3: Stock = reads_amount(U)
    s4: Stock = reads_amount(U)
    s5: Stock = reads_amount(U)
    s6: Stock = reads_amount(U)
    s7: Stock = reads_amount(U)
    k2 = parameter(5.67 * U, within=(0.001, 1000))
    k3 = parameter(0.91 * U, within=(0.001, 1000))
    k4 = parameter(0.96 * U, within=(0.001, 1000))
    k5 = parameter(0.61 * U, within=(0.001, 1000))
    k6 = parameter(1.05 * U, within=(0.001, 1000))
    k7 = parameter(2.27 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * enzyme / (1 + s2/k2 + s3/k3 + s4/k4 + s5/k5 + s6/k6 + s7/k7)
    maltose = cycle(rate=_available * s2/k2, per_cycle=[spend(1, s2), form(2, glucose)], publish_extent=True)
    trim3 = cycle(rate=_available * s3/k3, per_cycle=[move(1, s3, s2), form(1, glucose)], publish_extent=True)
    trim4 = cycle(rate=_available * s4/k4, per_cycle=[move(1, s4, s3), form(1, glucose)], publish_extent=True)
    trim5 = cycle(rate=_available * s5/k5, per_cycle=[move(1, s5, s4), form(1, glucose)], publish_extent=True)
    trim6 = cycle(rate=_available * s6/k6, per_cycle=[move(1, s6, s5), form(1, glucose)], publish_extent=True)
    trim7 = cycle(rate=_available * s7/k7, per_cycle=[move(1, s7, s6), form(1, glucose)], publish_extent=True)


surface = cell.stock(cytosol, "brush_border_mgam", U)
chains = {
    f"s{i}": cell.stock(cytosol, name + "_outside", U)
    for i, name in enumerate(("maltose", "maltotriose", "maltotetraose", "maltopentaose", "maltohexaose", "maltoheptaose"), 2)
}
# Matched N-terminal series from the same UniProt kinetics table.
parts: tuple[Component, ...] = (
    MaltaseDomain(enzyme=surface, glucose=glucose, **chains).named("ctmgam"),
    MaltaseDomain(enzyme=surface, glucose=glucose, k2=6.4 * U, k3=4.44 * U, k4=3.39 * U,
                  k5=9.14 * U, k6=9.76 * U, k7=13.12 * U, **chains).named("ntmgam"),
    *(Access(pool=s).named("mgam_" + name + "_access") for name, s in chains.items()),
    synthesis(surface, 0 * U / T, source="Optional mature apical enzyme pulse."),
    degradation(surface, 0.1 / T, source="Borrow SI 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, *chains.values())}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=surface).named("bl_l06_mgam_surface_access"),
)
