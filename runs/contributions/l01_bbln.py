"""BBLN recruitment to the epithelial K8/K18 network.

Q9BUW7, PMID 33857431 Fig. 7E reports K8/18 co-purification
with human BBLN in HEK293T lysates. Represent apical partition by
one accessible K8/K18 dimer equivalent in the existing contact pool.
Assume a BBLN-associated segment is spatially unavailable for CFTR
recycling. Co-purification does not determine stoichiometry or imply
direct molecular competition. No new keratin polymer is created.

Vary BBLN after equal K18 maturation and compare both CFTR recycling
routes and apical chloride transport. Each occupied opportunity
retains one BBLN, K8 and K18, outside both CFTR contact states.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dnajb6 import dimer
from runs.contributions.l02_nrxn2 import TransContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalKeratinContact(TransContact):
    source = (
        "Match K18 carrier capture at 1/(U T). Assume mean residence "
        "of 2 T, twice the channel return interval."
    )


free = cell.stock(cytosol, "apical_bbln", U)
bound = cell.stock(cytosol, "apical_bbln_krt8_krt18", U)
parts: tuple[Component, ...] = (ApicalKeratinContact(receptor=free, sites=dimer, occupied=bound),)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
