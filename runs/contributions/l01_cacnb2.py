"""Cardiac beta2-containing Cav1.2 cohort using the existing pore.

Q08289 379770 (IDA), GO:0086007. PMC3091197 reports residual L-type
currents after cardiomyocyte beta2 depletion in adult mice. Resolve one
beta2-dependent route without imposing beta2 on all conducting channels.
Assume one processed alpha2delta1 and one beta2 per alpha1C, borrowing
the assembly order and synthetic hazards from l08_cavassembly. Compare
activation at 1/T with equal precursor supply and limiting beta2.
Count beta2 in free, folded, assembled and surface states plus cumulative
activation. After opening, pore occupancy joins l12_cav12 for entry,
store release and subsequent SERCA demand. No electrical model.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_cavassembly import CavAssembly, pore
from runs.contributions.l12_cav12 import conducting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Alpha1CAccess(Component):
    source = "Assume both beta partners can bind at their unit-input rates before proportional scaling."
    free: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(free, capacity=ceiling * free, grant=proportional)


beta2 = cell.stock(cytosol, "available_cacnb2", U)
auxiliary = cell.stock(cytosol, "processed_cacna2d1", U)
folded = cell.stock(cytosol, "cacna1c_cacnb2", U)
assembled = cell.stock(cytosol, "intracellular_cav12_beta2_d1", U)
surface = cell.stock(cytosol, "closed_surface_cav12_beta2_d1", U)
access = Alpha1CAccess(free=pore)
assembly = CavAssembly(
    pore=pore, beta=beta2, auxiliary=auxiliary, folded=folded,
    assembled=assembled, surface=surface, conducting=conducting,
).named("cardiac_cav12_beta2")
parts: tuple[Component, ...] = (access, assembly)
# Optional pulse of preformed partners with no opening by default.
start: dict[Stock, Quantity] = {s: 0 * U for s in (beta2, auxiliary, folded, assembled, surface)}
