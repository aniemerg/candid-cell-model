"""Challenge shared endosomal sorting with a finite apoB48 particle pulse.

Compare l08_ldlr.recycle.restore and lipid delivery with and without
APOBR entry. Count occupied receptor in both receptor and Commander
balances. Cargo U counts whole particles, with no fixed lipid mass.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l08_commander as sorting
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApoBReturn(Component):
    source = (
        "Q0VD83 rows 383721 and 383726 (IDA). PMID 19661723 reports uptake "
        "of triglyceride-rich apoB48 particles by human cell lines. Assume "
        "one receptor equivalent delivers one particle. Recycling via the "
        "same finite sorting machinery as LDLR is a hypothesis, without "
        "assuming direct binding to Commander. Use its sorting scale and "
        "the illustrative RAB11B delivery delay. Occupancy removes capacity "
        "from other cargo until receptor dispatch."
    )
    outside: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    budget = share(available, capacity=ceiling * available, grant=proportional)
    entry = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(0.4 / T, nonnegative=True)
    uptake = cycle(
        rate=entry * outside * exposed,
        per_cycle=[move(1, outside, lipid), move(1, exposed, inside)], publish_extent=True,
    )
    reserve = cycle(
        rate=sorting.commander.sorting * inside * available,
        per_cycle=[spend(1, inside), spend(1, available), form(1, occupied)], publish_extent=True,
    )
    recycle = cycle(
        rate=delivery * occupied,
        per_cycle=[spend(1, occupied), form(1, available), form(1, exposed)], publish_extent=True,
    )


outside = cell.stock(cytosol, "apob48_particles_outside", U)
lipid = cell.stock(cytosol, "imported_apob48_particles", U)
surface = cell.stock(cytosol, "surface_apobr", U)
internal = cell.stock(cytosol, "internal_apobr", U)
occupied = cell.stock(cytosol, "apobr_commander_in_use", U)
traffic = ApoBReturn(outside=outside, lipid=lipid, exposed=surface, inside=internal,
                     available=sorting.localized, occupied=occupied)
parts: tuple[Component, ...] = (
    traffic,
    # The surface cohort is the APOBR dimer, and it is now taken by two
    # ligand classes: the apoB48 particles entering here and the VLDL
    # bound in l08_apobr_vldl, which recognise the same determinant.
    # The owner publishes its one allocation.
    Access(pool=surface).named("surface_apobr_access"),
)
# As in LDLR, use a closed surface cohort and cytosol location labels.
# No baseline added particles. Synthetic receptor and turnover scales.
start: dict[Stock, Quantity] = {
    outside: 0 * U, lipid: 0 * U, surface: 0.5 * U, internal: 0 * U, occupied: 0 * U,
}
