"""Thyroid follicle only. Track apical TPO against reverse pendrin
exchange at fixed luminal peroxide. Count each thyroglobulin site
once and one iodine per MIT, two per DIT. No free hormone release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_pendrin import lumen_i
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Organification(Component):
    source = (
        "P07202 RHEA:23336 iodide oxidation. Endotext NBK285550 "
        "thyroglobulin organification motivates the coupled net reaction "
        "using one iodide and one H2O2 per ring substitution, buffering "
        "protons and water. No free iodine intermediate assumed. Use "
        "equal 1 U site competition and substrate half-scales, 1/T "
        "turnover giving 0.125 U/T at unit inputs near the pendrin "
        "reverse exchange scale. Assume heme already bound."
    )
    enzyme: Stock = reads_amount(U)
    iodide: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = (turnover * enzyme * iodide / (1 * U + iodide)
             * peroxide / (1 * U + peroxide) / (1 * U + bare + mono))
    first = cycle(rate=_rate * bare,
                  per_cycle=[move(1, bare, mono), spend(1, iodide), spend(1, peroxide)], publish_extent=True)
    second = cycle(rate=_rate * mono,
                   per_cycle=[move(1, mono, double), spend(1, iodide), spend(1, peroxide)], publish_extent=True)


active, peroxide, tyr, mit, dit = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "apical_holo_tpo", "follicular_h2o2", "follicular_tg_tyr", "follicular_tg_mit", "follicular_tg_dit",
    )
)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U/T, source="Optional apical thyroid peroxidase delivery."),
    degradation(active, 0.05/T, source="Assume 20 T mean surface lifetime."),
    Organification(enzyme=active, iodide=lumen_i, peroxide=peroxide, bare=tyr, mono=mit, double=dit),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
