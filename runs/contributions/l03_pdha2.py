"""Optional germ-cell E1 cohort enters the same active PDC inventory.

CPX-6242 Identifiers and Complex properties (ECO:0005547). The inferred
80 PDHA2 and 80 PDHB correspond to about 40 E1 tetramers at full loading.
Count available docking sites on otherwise competent cores, allowing
partial occupancy. Leave (0) cofactor multiplicity unknown. PMID 16436377
compared recombinant human PDH2 and PDH1 in a PDC assay and found similar
kinetic parameters, motivating pooling after assembly. This loses isoform
identity and assumes the same effective PDK4 and PDP2 regulation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import pdc
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class GermCellE1Assembly(Component):
    source = (
        "CPX-6242. Pair two alpha and two beta subunits per newly active E1 "
        "equivalent. Assume stable imported proteins and implicit TPP loading. "
        "A lumped assembly rate linear in both supplies gives 0.25 U/T at "
        "2 U each and one available docking site unit."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(0.0625 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * alpha * beta * vacant,
        per_cycle=[spend(2, alpha), spend(2, beta), spend(1, vacant), form(1, active)],
        publish_extent=True,
    )


alpha = cell.stock(matrix, "free_pdha2", U)
beta = cell.stock(matrix, "free_pdhb", U)
vacant = cell.stock(matrix, "pdc_vacant_e1_sites", U)
assembly = GermCellE1Assembly(alpha=alpha, beta=beta, vacant=vacant, active=pdc)
parts: tuple[Component, ...] = (assembly,)
# Baseline excludes the germ-cell pulse. For replacement, start pdc at 0 U
# and supply 2 U alpha with these synthetic partner and vacancy reserves.
start: dict[Stock, Quantity] = {alpha: 0 * U, beta: 2 * U, vacant: 1 * U}
