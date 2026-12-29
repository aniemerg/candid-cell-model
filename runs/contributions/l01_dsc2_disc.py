"""PMID 21062920 supports normal DSC2a recruitment of plakoglobin
at the intercalated disc. PMC4932976 supports heterophilic adhesion.
Select cardiac DSC2a from the free surface pool and supply explicit
opposed DSG2. Set epithelial junction.formation to zero for this
scenario and omit keratin. Compare nuclear JUP availability and
anchored sites across opposed DSG2 inputs.

Count one DSC2a, DSG2 and JUP per plaque or tether. The tether
also holds one desmoplakin-accessible desmin footprint. Assume
permissive plakophilin and desmoplakin. No filament mass created.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dsc2 import mobile, bath
from runs.contributions.l06_procdh1 import gamma
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DiscPlaque(Component):
    source = (
        "Assume coincident JUP recruitment and calcium-dependent "
        "contact formation with negligible bath depletion. Borrow "
        "DSC3a 1 T assembly at unit partners and 0.4/T release. "
        "Resolve one effective cytoskeletal tether per plaque."
    )
    surface: Stock = reads_amount(U)
    opposed: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    plaque: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.4 / T, nonnegative=True)
    meet = cycle(rate=capture * surface * opposed * calcium * linker,
                 per_cycle=[move(1, surface, plaque), spend(1, opposed), spend(1, linker)])
    leave = cycle(rate=off * plaque,
                  per_cycle=[move(1, plaque, surface), form(1, opposed), form(1, linker)])
    anchor = cycle(rate=on * plaque * site, per_cycle=[move(1, plaque, held), spend(1, site)],
                   publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, plaque), form(1, site)])


opposed, plaque, site, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "opposed_disc_dsg2", "disc_dsc2a_dsg2_jup", "disc_desmin_sites", "disc_dsc2a_jup_desmin",
))
parts: tuple[Component, ...] = (
    DiscPlaque(surface=mobile, opposed=opposed, calcium=bath, linker=gamma, plaque=plaque, site=site, held=held),
    Access(pool=mobile).named("surface_dsc2_access"),
    Access(pool=plaque).named("disc_dsc2a_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
