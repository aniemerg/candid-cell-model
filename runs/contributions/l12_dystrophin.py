"""Reactome 99 R-HSA-9913335, PMC2121071 skeletal-muscle
dystrophin-glycoprotein complex cosedimentation with F-actin.
Follow the laminin-211 bound, nidogen-free cohort. Treat filament
amount as a proxy for excess accessible cortical tracks, as in
l12_myo1a. Do not remove actin protomers from the polymer pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l02_sarcolemma import docked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActinAnchor(Component):
    source = (
        "In muscle assume one available dystrophin per captured DAG1 pair. "
        "Lump dystrophin docking and track contact. Borrow l02_sarcolemma "
        "1/T association at unit partners and 0.1/T release. Assume anchored "
        "complexes leave the exchangeable surface fraction until release. "
        "This bounds effects on nidogen recruitment without site exclusion data."
    )
    surface: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    anchor = cycle(rate=bind * linker * tracks * surface,
                   per_cycle=[move(1, surface, anchored), spend(1, linker)], publish_extent=True)
    detach = cycle(rate=release * anchored,
                   per_cycle=[move(1, anchored, surface), form(1, linker)])


linker = cell.stock(cytosol, "available_dystrophin", U)
anchored = cell.stock(cytosol, "actin_anchored_dgc_laminin211", U)
anchor = ActinAnchor(surface=docked, linker=linker, tracks=filament, anchored=anchored)
# The available pool is spent by this anchor, by the 221, nidogen and
# ligand variants, and by the synemin and keratin-19 routes, and is
# supplied by l02_ank2_dmd. One policy for all of them, here.
parts: tuple[Component, ...] = (anchor,
                               Access(pool=linker).named("available_dystrophin_access"))
# Include anchored in both DAG1 and laminin-211 totals.
start: dict[Stock, Quantity] = {linker: 0 * U, anchored: 0 * U}
