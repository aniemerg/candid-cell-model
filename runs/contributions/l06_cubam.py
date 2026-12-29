"""Apical Cubam pulse. Compare return rates at equal external IF-B12.

Count receptor in surface, docked, loaded and internal pools, cargo in
external, docked, loaded and delivered pools. Loaded also holds one DAB2
equivalent from the pit budget used by l12_prl. Follow competing pit use.
Endosomal cargo is not matrix adenosylcobalamin.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CubamEntry(Component):
    source = (
        "CPX-5774 Identifiers and Description, three CUBN per AMN, "
        "calcium occupancy implicit. Assume one effective cargo site per "
        "complex. PMC2964065, mammalian expression studies support DAB2 "
        "or ARH recruitment by AMN. Resolve only the DAB2 route. Lump "
        "cargo dissociation with entry and assume return on the 0.4/T "
        "l11_recycling timescale. Synthetic pit kinetics as in l12_prl."
    )
    exposed: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(2 / (U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    recycling = parameter(0.4 / T, nonnegative=True)
    dock = cycle(
        rate=binding * exposed * cargo,
        per_cycle=[spend(1, cargo), move(1, exposed, docked)],
    )
    recruit = cycle(
        rate=recruitment * docked * adaptor,
        per_cycle=[spend(1, adaptor), move(1, docked, loaded)],
    )
    enter = cycle(
        rate=entry * loaded,
        per_cycle=[move(1, loaded, internal), form(1, adaptor), form(1, delivered)],
        publish_extent=True,
    )
    recycle = flow(source=internal, target=exposed, rate=recycling * internal, publish_total=True)


surface = cell.stock(cytosol, "apical_cubam", U)
cargo = cell.stock(cytosol, "external_if_b12", U)
docked = cell.stock(cytosol, "cubam_if_b12", U)
loaded = cell.stock(cytosol, "pit_cubam_if_b12", U)
internal = cell.stock(cytosol, "recycling_cubam", U)
delivered = cell.stock(cytosol, "endosomal_if_b12", U)
uptake = CubamEntry(exposed=surface, cargo=cargo, docked=docked, adaptor=pit, loaded=loaded,
                    internal=internal, delivered=delivered)
parts: tuple[Component, ...] = (
    uptake,
    # The apical cohort is now docked by two ligands: IF-B12 here and
    # filtered apoA-I in l08_cubam_apoa1 (PMID 10371504), which is the
    # competition for one receptor. The owner publishes its allocation.
    Access(pool=surface).named("apical_cubam_access"),
)
# Closed receptor cohort. Use location labels as in the existing PRL route.
start: dict[Stock, Quantity] = {
    surface: 0.25 * U, cargo: 0 * U, docked: 0 * U, loaded: 0 * U, internal: 0 * U, delivered: 0 * U,
}
