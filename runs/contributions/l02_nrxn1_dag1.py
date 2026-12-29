"""R-HSA-2426263. Opposing matriglycan competes for neurexin-1.

PMC4183798 supports competition with neuroligin at the LNS6 domain
shared between alpha and beta neurexin. Select a compatible NRXN1
beta pulse without the splice-site 4 insert. Count calcium-supported
trans contacts with a glycosylated alpha-dystroglycan site on the
opposing membrane. This site is a finite boundary input like NLGN1,
distinct from the modeled cell's own DAG1 synthesis and delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_cask import free, marked
from runs.contributions.l02_nrxn2 import TransContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DystroglycanContactAccess(Component):
    source = (
        "Allow both unit demands on the opposing sites and on "
        "phosphorylated NRXN1. Reuse CASK free receptor allocation. "
        "Assume one contact excludes another during occupancy."
    )
    sites: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(sites, capacity=limit * sites, grant=proportional)
    modified_access = share(phospho, capacity=limit * phospho, grant=proportional)


class MatriglycanContact(TransContact):
    source = (
        "Use NLGN1 encounter scale at unit sites and 2 T residence "
        "without assigning a phosphorylation-dependent affinity."
    )


sites = cell.stock(cytosol, "opposing_dag1_matriglycan_sites", U)
contact = cell.stock(cytosol, "nrxn1_beta_dag1_trans", U)
phospho = cell.stock(cytosol, "nrxn1_beta_phospho_dag1_trans", U)
parts: tuple[Component, ...] = (
    DystroglycanContactAccess(sites=sites, phospho=marked),
    MatriglycanContact(receptor=free, sites=sites, occupied=contact).named("nrxn1_dag1"),
    MatriglycanContact(receptor=marked, sites=sites, occupied=phospho).named("phospho_nrxn1_dag1"),
)
# At equal compatible NRXN1 and opposing NLGN1 vary DAG1 availability.
# Compare CASK capture and NRXN2 contacts. Both bound states count
# in NRXN1 and site totals, only phospho holds a phosphate equivalent.
start: dict[Stock, Quantity] = {sites: 0 * U, contact: 0 * U, phospho: 0 * U}
