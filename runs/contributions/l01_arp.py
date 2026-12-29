"""Follow an explicitly supplied cohort of preassembled Arp2/3 complexes.

R03 CPX-2592, ComplexTab 2315, Identifiers lists seven single-copy
participants. Count intact complexes throughout. All rates are synthetic.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.destinations import filament
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class SideBinding(Component):
    source = (
        "CPX-2592 Description, GO:0003779. Use filament subunits as a proxy "
        "for accessible sides, with implicit basal activators. Assume "
        "reversible binding of competent complexes without resolving geometry or site exclusion."
    )
    polymer: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    # Competing activators draw proportionally on the same mobile complexes.
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(available, capacity=ceiling * available, grant=proportional)
    association = parameter(0.7 / (U * T), nonnegative=True)
    dissociation = parameter(0.3 / T, nonnegative=True)
    bind = flow(source=available, target=recruited, rate=association * polymer * available)
    detach = flow(source=recruited, target=available, rate=dissociation * recruited,
                  publish_total=True)


class BranchGrowth(Component):
    source = (
        "CPX-2592 Description, GO:0034314. Approximate daughter growth by "
        "additional incorporation per recruited template. ACTR2 and ACTR3 "
        "mimic a dimer but contribute no ACTB. Count gross additions only. "
        "All incorporated subunits share the existing turnover route."
    )
    recruited: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    # Basal and daughter ends compete for the same mobilizable ACTB.
    ceiling = parameter(1 / T, nonnegative=True)
    sharing = share(monomer, capacity=ceiling * monomer, grant=proportional)
    elongation = parameter(0.5 / (U * T), nonnegative=True)
    addition = flow(source=monomer, target=polymer, rate=elongation * recruited * monomer,
                    publish_total=True)


free = cell.stock(cytosol, "cpx2592_free", U)
bound = cell.stock(cytosol, "cpx2592_filament_bound", U)
binding = SideBinding(polymer=filament, available=free, recruited=bound)
branching = BranchGrowth(recruited=bound, monomer=actb_protein, polymer=filament)
parts: tuple[Component, ...] = (binding, branching)
# The original growth-only comparison has no added cohort. Endogenous abundance is unknown.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
