"""Conditional testis-enriched DUSP13B, excluding muscle DUSP13A.

PMID 21360282 found stronger inactivation of JNK than ERK in cells.
Represent that ranking as direct competition for an accessible cytosolic
DUSP13B cohort in a pulse with negligible active p38. Cellular selectivity
does not determine affinity, relative rates or the order of hydrolysis.
Use the shared threonine-primed intermediates for both routes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_marcksl1 import jnk
from runs.contributions.l10_dusp6 import single
from runs.contributions.l10_dusp7 import active as erk
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_lzk import primed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MapkChoice(Component):
    source = (
        "Q9UII6 RHEA:10684. Assume tyrosine hydrolysis first as for "
        "DUSP16 and DUSP6, leaving completion to those phosphatases. "
        "Assume common 1 U half scale, 1/T JNK turnover and half that "
        "for ERK2. One Pi per conversion with buffered water."
    )
    enzyme: Stock = reads_amount(U)
    jnk_dual: Stock = reads_amount(U)
    jnk_thr: Stock = reads_amount(U)
    erk_dual: Stock = reads_amount(U)
    erk_thr: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    relative = parameter(0.5, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + jnk_dual + erk_dual)
    jnk_reset = cycle(rate=_rate * jnk_dual,
                      per_cycle=[move(1, jnk_dual, jnk_thr), form(1, pi)], publish_extent=True)
    erk_reset = cycle(rate=relative * _rate * erk_dual,
                      per_cycle=[move(1, erk_dual, erk_thr), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_dusp13b", U)
parts: tuple[Component, ...] = (
    MapkChoice(enzyme=active, jnk_dual=jnk, jnk_thr=primed, erk_dual=erk, erk_thr=single, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional DUSP13B-positive context."),
    degradation(active, 0.1 / T, source="Borrow DUSP16 10 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
