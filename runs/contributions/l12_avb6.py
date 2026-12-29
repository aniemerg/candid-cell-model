"""Finite matrix contacts of a preassembled αVβ6 cohort.

R03 CPX-1820, ComplexTab 612: P06756(1), P18564(1), ECO:0000353.
Use the existing cytosol ledger for membrane-associated quantities and
the number of external sites facing that membrane. No soluble fibronectin
or overlap with generic MYO6 cargo. Ignore synthesis and degradation over
one redistribution experiment. U and T are illustrative.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixContact(Component):
    source = (
        "PMID 8120056: human SW480 attachment to fibronectin with β6 expression. "
        "Assume one immobile accessible site per occupied receptor. Sites stay "
        "at the matrix, so uptake requires release. This excludes soluble "
        "ligands and matrix extraction. Assume half occupancy at equilibrium "
        "for equal one-unit pools before uptake starts."
    )
    exposed: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    # Mobile receptors can bind or internalize, with a common access ceiling.
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(exposed, capacity=ceiling * exposed, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * exposed * vacant,
        per_cycle=[spend(1, exposed), spend(1, vacant), form(1, bound)],
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[spend(1, bound), form(1, vacant), form(1, exposed)],
    )


class ReceptorTraffic(Component):
    source = (
        "R03 CPX-1820 Description and Ramsay et al., PMID 17545607 Fig 3, "
        "VB6 cells: internal pools approach steady state by 30 min, recycling "
        "distinguishable from uptake. Borrow separate routes only. Use shared "
        "pit-associated DAB2 as a proxy for coated pit availability, without "
        "assuming a direct receptor interaction. At 0.5 U proxy set uptake "
        "equal to the illustrative 0.4/T return rate of l11_recycling. "
        "No conversion from minutes to T or specific recycling GTPase assumed."
    )
    pits: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    uptake = parameter(0.8 / (U * T), nonnegative=True)
    recycling = parameter(0.4 / T, nonnegative=True)
    internalize = flow(
        source=exposed, target=inside, rate=uptake * pits * exposed, publish_total=True,
    )
    restore = flow(source=inside, target=exposed, rate=recycling * inside, publish_total=True)


exposed = cell.stock(cytosol, "avb6_surface_free", U)
vacant = cell.stock(cytosol, "fibronectin_contact_sites_free", U)
bound = cell.stock(cytosol, "avb6_fibronectin_contacts", U)
inside = cell.stock(cytosol, "avb6_internal", U)
contact = MatrixContact(exposed=exposed, vacant=vacant, bound=bound)
traffic = ReceptorTraffic(pits=pit, exposed=exposed, inside=inside)
parts: tuple[Component, ...] = (contact, traffic)
start: dict[Stock, Quantity] = {exposed: 0.5 * U, vacant: 0.5 * U, bound: 0.5 * U, inside: 0 * U}
