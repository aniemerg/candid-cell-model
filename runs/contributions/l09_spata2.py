"""Q9UM82. PMC5031558 reports a 2:2 complex and approximately
twofold enhancement of catalytic efficiency in fluorescent diUb
assays. Transfer only this ratio to dilute free K63 dimers. Compare
AMSH capture and monomer recovery at matched total CYLD. Count
two CYLD chains per free or bound enzyme and two SPATA2 per bound
enzyme. Exclude receptor complexes and linear chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2v1 import chain, ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CyldControl(Component):
    source = (
        "Lump two adaptor contacts at unit inputs over 1 T, 2 T "
        "residence. Assume basal 1/(U T) per CYLD dimer on the AMSH "
        "encounter scale. Buffered water. Return both Ub to E1 supply."
    )
    enzyme: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    enhanced: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    bind = cycle(rate=on * enzyme * adaptor * adaptor,
                 per_cycle=[move(1, enzyme, enhanced), spend(2, adaptor)])
    release = cycle(rate=off * enhanced, per_cycle=[move(1, enhanced, enzyme), form(2, adaptor)])
    hydrolyze = cycle(rate=activity * (enzyme + gain * enhanced) * substrate,
                      per_cycle=[spend(1, substrate), form(2, product)], publish_extent=True)


enzyme, adaptor, enhanced = states = tuple(cell.stock(cytosol, name, U) for name in (
    "soluble_cyld_dimer", "free_spata2", "cyld_spata2_tetramer",
))
parts: tuple[Component, ...] = (
    CyldControl(enzyme=enzyme, adaptor=adaptor, enhanced=enhanced, substrate=chain, product=ubiquitin),
    *(part for pool, label in ((enzyme, "cyld"), (adaptor, "spata2")) for part in (
        Access(pool=pool).named(label + "_free_access"),
        synthesis(pool, 0 * U / T, source="Optional soluble pulse."),
        degradation(pool, 0.1 / T, source="Borrow AMSH free lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
