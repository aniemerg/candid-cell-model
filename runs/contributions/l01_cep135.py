"""License an optional centriole material cohort for CCDC78 growth.

Q66GS9. PMC3630357 identifies CEP135 contacts with human SAS6,
CPAP and microtubules. Resolve recruitment to preassembled SAS6
cartwheel sets and subsequent capture of CPAP-bearing microtubule
wall sets. These are matched sets per nascent centriole, not single
protein copies. Wall stock includes remaining structural material
and excludes soluble and dynamic lattice stocks. No new nucleation.

Replace a direct l02_ccdc78 material input with the corresponding
unassembled sets. Vary available CEP135 sets and compare nascent
centrioles and CPLANE recruitment. Each complete set retains all
three inputs through later states. Only incomplete contacts reverse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_ccdc78 import material
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpokeContact(TransContact):
    source = "Assume 1/(U T) first encounter and 2 T residence pending wall recruitment."


class WallCapture(Component):
    source = (
        "Assume cartwheel contact first and stable wall attachment "
        "at the 1/(U T) CCDC78 assembly scale. Order is illustrative."
    )
    spoke: Stock = reads_amount(U)
    wall: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=assembly * spoke * wall, per_cycle=[move(1, spoke, ready), spend(1, wall)],
                 publish_extent=True)


cartwheel, linker, spoke, wall = (cell.stock(cytosol, label, U) for label in (
    "sas6_cartwheel_sets", "cep135_linker_sets", "sas6_cep135_sets", "cenpj_wall_sets",
))
parts: tuple[Component, ...] = (
    SpokeContact(receptor=cartwheel, sites=linker, occupied=spoke),
    Access(pool=spoke).named("sas6_cep135_access"),
    WallCapture(spoke=spoke, wall=wall, ready=material),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cartwheel, linker, spoke, wall)}
