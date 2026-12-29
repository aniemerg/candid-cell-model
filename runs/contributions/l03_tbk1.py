"""R-HSA-9824894 and PMID 38287189. At an existing autophagic
contact model intermolecular Ser172 phosphorylation in an assembly
of OPTN, TBK1 and K63-ubiquitinated outer membrane proteins. Follow
only the localized kinase cohort. No activation of bulk TBK1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ContactActivation(Component):
    source = (
        "Each normalized patch carries one TBK1 site and one OPTN. "
        "Count one target per encounter, retaining the neighbor. Assume "
        "basal activity at one tenth of the activated unit-input hazard "
        "of 1/T, allowing initiation without a seeded phosphoprotein. "
        "Assume long phosphosite residence during this pulse."
    )
    loaded: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    initiation = parameter(0.1 / (U * U * T), nonnegative=True)
    propagation = parameter(1 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(
        rate=(initiation * loaded + propagation * activated) * loaded * atp,
        per_cycle=[spend(1, loaded), spend(1, atp), form(1, activated), form(1, adp)],
        publish_extent=True,
    )


loaded = cell.stock(cytosol, "mito_k63ub_tbk1_optn", U)
activated = cell.stock(cytosol, "mito_k63ub_ps172_tbk1_optn", U)
activation = ContactActivation(loaded=loaded, activated=activated, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (activation,)
# Compare unit contact pulse with propagation disabled. Only activated
# patches can supply the later Ser177 step in this branch. Count one
# ADP per new TBK1 mark, separate from subsequent OPTN phosphorylation.
start: dict[Stock, Quantity] = {loaded: 0 * U, activated: 0 * U}
