"""R-HSA-3221843. PMID 11310843 demonstrated MSR-dependent
adhesion to denatured type I collagen. Select the post-cleavage
gelatin cohort. Do not infer internalization from adhesion.
Each contact retains one receptor unit and one gelatin set until
release. No additional receptor expression assigned.

At fixed extracellular tracer input compare MSR1 availability for
lipid uptake as denatured collagen accumulates. Occupied gelatin
also leaves the FN1 and gelatinase pools. Use their existing allocation.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_mmp15 import gelatin
from runs.contributions.l11_msr1 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScavengerContact(MatrixContact):
    source = "PMID 11310843. Borrow MSR1 tracer 1/(U T) capture and 2 T residence."


class ScavengerAccess(Component):
    source = "Assume 2/T shared access to free MSR1 across matrix and tracer."
    free: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)


contact = cell.stock(cytosol, "surface_msr1_gelatin_i", U)
parts: tuple[Component, ...] = (
    ScavengerAccess(free=receptor).named("msr1_matrix_scavengeraccess"),
    ScavengerContact(receptor=receptor, matrix=gelatin, bound=contact),
)
start: dict[Stock, Quantity] = {contact: 0 * U}
