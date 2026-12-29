"""Q8IVT2, PMID 35443169 supports epithelial rootlet stabilization,
actin bundling and exclusion from ezrin-decorated polymer. Consider
a brush-border pulse. Exclude distal ACTB already held by ezrin
through the existing filament ledger. Vary ezrin tethering and read
crosslinks and free polymer. Count one polymer equivalent per single
contact and two per bridge, with one effective MISP unit in either.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RootletBundle(Component):
    source = (
        "Approximate sequential encounters with two distinct filaments "
        "by their available ACTB. Borrow ezrin 1/(U T) capture and "
        "2 T residence and IPP 4 T bridge lifetime. Contacts protect "
        "polymer until release. No filament length or force inferred."
    )
    unit: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    slip = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=on * unit * polymer, per_cycle=[move(1, unit, single), spend(1, polymer)])
    release = cycle(rate=off * single, per_cycle=[move(1, single, unit), form(1, polymer)])
    bundle = cycle(rate=on * single * polymer,
                   per_cycle=[move(1, single, bridge), spend(1, polymer)], publish_extent=True)
    loosen = cycle(rate=slip * bridge, per_cycle=[move(1, bridge, single), form(1, polymer)])


unit, single, bridge = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_rootlet_misp", "misp_actb_contact", "misp_actb_bridge")
)
parts: tuple[Component, ...] = (
    RootletBundle(unit=unit, polymer=filament, single=single, bridge=bridge),
    Access(pool=unit).named("rootlet_misp_access"),
    Access(pool=single).named("rootlet_misp_contact_access"),
    synthesis(unit, 0 * U / T, source="Optional epithelial MISP input."),
    degradation(unit, 0.05 / T, source="Assume free lifetime five bridge residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
