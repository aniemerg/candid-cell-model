"""R-HSA-373736. J Cell Biol 210:663 (2015) growth cones.
Compare central L1CAM and FGD1 recruitment as PAK1 varies. Each
moving contact holds one L1CAM, one filament unit, one cortactin
and one doubly phosphorylated shootin1a. Return intact polymer
and clutch on both detachment and successful transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_l1_flow import central
from runs.contributions.l01_l1cam import surface
from runs.contributions.l01_shtn1 import engaged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ShootinTransport(Component):
    source = ("Assume simultaneous actin and receptor capture at unit "
              "hazard with unit partners. Use the same 2 T transit "
              "and 2 T competing escape as the ERM route.")
    clutch: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=capture * clutch * receptor * polymer,
                 per_cycle=[move(1, receptor, moving), spend(1, clutch), spend(1, polymer)])
    abort = cycle(rate=off * moving,
                  per_cycle=[move(1, moving, receptor), form(1, clutch), form(1, polymer)])
    deliver = cycle(rate=transit * moving,
                    per_cycle=[move(1, moving, arrived), form(1, clutch), form(1, polymer)],
                    publish_extent=True)


moving = cell.stock(cytosol, "l1cam_shootin_cortactin_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=engaged).named("shootin_clutch_access"),
    Access(pool=moving).named("shootin_flow_access"),
    ShootinTransport(clutch=engaged, receptor=surface, polymer=filament, moving=moving, arrived=central),
)
start: dict[Stock, Quantity] = {moving: 0 * U}
