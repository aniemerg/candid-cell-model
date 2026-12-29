"""Reversibly exclude idle Pol III from initiation.

Q9H063 GO:0016480. Pol III-Maf1 structural and recruitment work
(PMID 20887893) motivates blocking promoter entry without dislodging
elongating polymerase. Transfer that mechanism to both human forms
with equal binding rates. Occluded enzymes retain all subunits until
release. Use a fixed active nuclear cohort one quarter the initial
Pol III inventory. Localization and phosphoregulation remain implicit.
The assumed 2 T residence spans four 0.5 T precursor completion intervals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_pol3gl as gl, l07_pol3 as g
from runs.nuclear_inventory import cell, nucleus


class Maf1Binding(Component):
    source = "Q9H063. One available MAF1 unit sequesters one idle polymerase."
    free: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    repressed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * free * enzyme,
        per_cycle=[spend(1, free), spend(1, enzyme), form(1, repressed)],
    )
    return_enzyme = cycle(
        rate=release * repressed,
        per_cycle=[spend(1, repressed), form(1, enzyme), form(1, free)],
    )


free = cell.stock(nucleus, "active_nuclear_maf1", U)
bound_g = cell.stock(nucleus, "maf1_pol3g", U)
bound_gl = cell.stock(nucleus, "maf1_pol3gl", U)
parts: tuple[Component, ...] = (
    gl.PolIIIAllocation(available=free).named("maf1_access"),
    Maf1Binding(free=free, enzyme=g.pol3g, repressed=bound_g).named("maf1_g"),
    Maf1Binding(free=free, enzyme=gl.free, repressed=bound_gl).named("maf1_gl"),
)
start: dict[Stock, Quantity] = {free: 0.25 * U, bound_g: 0 * U, bound_gl: 0 * U}
