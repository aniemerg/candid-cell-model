"""Q96KG9 and PMIDs 18556652, 24481816 support KDEL receptor
return and SCYL1 association with COPG2 and ARF4. Supply a distinct
gamma2 coatomer cohort, excluding the existing COPG1 capacity.
Assume an accessible fraction of the shared Golgi ARF4 pulse.
Compare ER receptor return and free ARF4 at matched receptor input
with varying SCYL1. Each held or loaded complex contains one coat,
one functional SCYL1 oligomer and one ARF4-GTP. Only loaded holds
KDEL receptor and its cargo. Return to the shared inbound route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_arf4 import active, inactive, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_git2 import occupied, inbound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScylSorting(Component):
    source = (
        "Assume cooperative ternary recruitment at 1/T with unit "
        "partners and 2 T escape. Borrow GIT2 KDEL reference "
        "capture at 0.5/T with unit cargo, COPI 1.6/T release "
        "and lump GAP-driven GTP hydrolysis with uncoating. "
        "No SCYL1 kinase activity."
    )
    factor: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(1.6 / T, nonnegative=True)
    recruit = cycle(rate=assemble * factor * coat * arf,
                    per_cycle=[move(1, factor, held), spend(1, coat), spend(1, arf)])
    escape = cycle(rate=off * held,
                   per_cycle=[move(1, held, factor), form(1, coat), form(1, arf)])
    select = cycle(rate=capture * held * cargo,
                   per_cycle=[move(1, held, loaded), spend(1, cargo)])
    uncoat = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, returned), form(1, factor), form(1, coat),
                              form(1, reset), form(1, pi)], publish_extent=True)


factor, coat, held, loaded = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("scyl1_oligomers", "copg2_coatomer", "scyl1_copg2_arf4", "scyl1_copg2_arf4_kdelr")
)
parts: tuple[Component, ...] = (
    ScylSorting(factor=factor, coat=coat, arf=active, held=held, cargo=occupied, loaded=loaded,
                returned=inbound, reset=inactive, pi=phosphate_c),
    *(Access(pool=s).named(f"scyl1_access_{i}") for i, s in enumerate((factor, active, held, occupied))),
    synthesis(factor, 0 * U / T, source="Optional SCYL1 supply with COPG2."),
    degradation(factor, 0.05 / T, source="Assume 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
