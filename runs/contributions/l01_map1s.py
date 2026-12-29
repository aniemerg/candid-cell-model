"""PMID 21262964 MAP1S-dependent LC3 recruitment to stable
microtubules and PMC3336082 external LC3-II bridge model. Compare
NSF demand and lysosome use across MAP1S inputs. Each tethered unit
retains one sealed carrier with its original LC3-PE and one MAP1S.
The same SNARE and lysosome slots are spent by both delivery routes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MapDelivery(Component):
    source = (
        "Assume nonlimiting lattice contacts with 1 U polymer midpoint "
        "for capture and 1 T encounter at saturation and unit MAP1S. "
        "Test twofold enhancement of target encounter for positioned "
        "carriers, with immediate bridge release on fusion. No direct "
        "fusion activity or measured motor velocity assigned."
    )
    adaptor: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    received: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    gain = parameter(2, nonnegative=True)
    bind = cycle(rate=capture * adaptor * carrier * tracks / (1 * U + tracks),
                 per_cycle=[move(1, carrier, held), spend(1, adaptor)])
    detach = cycle(rate=release * held, per_cycle=[move(1, held, carrier), form(1, adaptor)])
    fuse = cycle(rate=gain * ph.fusion.pairing * held * snare * slot,
                 per_cycle=[move(1, held, received), move(1, snare, cis), move(1, slot, spent),
                            form(1, surface), form(1, adaptor)], publish_extent=True)


adaptor = cell.stock(cytosol, "lc3_compatible_map1s", U)
held = cell.stock(cytosol, "map1s_closed_lc3_carrier", U)
parts: tuple[Component, ...] = (
    MapDelivery(adaptor=adaptor, tracks=polymer, carrier=ph.closed, held=held, snare=ph.ready,
                slot=ph.lys.ready, cis=ph.cis, spent=ph.lys.spent, received=ph.delivered, surface=ph.outer),
    Access(pool=ph.closed).named("map1s_carrier_access"),
    Access(pool=held).named("map1s_delivery_access"),
)
start: dict[Stock, Quantity] = {adaptor: 0 * U, held: 0 * U}
