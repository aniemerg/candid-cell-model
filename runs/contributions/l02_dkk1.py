"""O94907 GO:1904723. Availability of unoccupied LRP6 for Wnt binding.

PMC2490777 reports antagonism without increased endogenous LRP6
internalization. Include Kremen2-associated uptake only in a separate
supplied context. Cytosol-indexed surface complexes, external ligand and
internal cargo are distinct. No claim of obligatory receptor degradation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoreceptorOccupancy(Component):
    source = (
        "Assume one ligand per receptor blocks access to a representative "
        "Wnt complex. Borrow l06_insr pit availability as a proxy only. "
        "Assume 1 T capture and conditional uptake at unit partners, "
        "2 T residence. Retain all three partners in internal cargo."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    kremen: Stock = reads_amount(U)
    pits: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * ligand * receptor,
                 per_cycle=[spend(1, ligand), spend(1, receptor), form(1, occupied)])
    leave = cycle(rate=dissociation * occupied,
                  per_cycle=[spend(1, occupied), form(1, receptor), form(1, ligand)])
    enter = cycle(rate=uptake * occupied * kremen * pits,
                  per_cycle=[spend(1, occupied), spend(1, kremen), form(1, internal)])


ligand, receptor, occupied, kremen, internal = (
    cell.stock(cytosol, name, U) for name in
    ("external_dkk1", "surface_lrp6", "dkk1_lrp6", "surface_kremen2", "internal_dkk1_lrp6_kremen2")
)
route = CoreceptorOccupancy(ligand=ligand, receptor=receptor, occupied=occupied,
                            kremen=kremen, pits=pit, internal=internal)
parts: tuple[Component, ...] = (route,)
# Closed unit receptor cohort. Ligand and Kremen2 independently supplied.
start: dict[Stock, Quantity] = {
    ligand: 0 * U, receptor: 1 * U, occupied: 0 * U, kremen: 0 * U, internal: 0 * U,
}
