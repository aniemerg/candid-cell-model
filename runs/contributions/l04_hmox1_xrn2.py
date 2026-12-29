"""PMID 21102410. The Star-PAP route gives an upstream HMOX1
product for tail addition and a downstream CPSF73 fragment.
R-HSA-9970193 and PMC1920172 support XRN2 disposal after cleavage.
Transfer the FOS processing assumption to this nuclear fragment.
Assume accessible 5' phosphate after product release, no additional
CPSF73 recruitment or duplicate Pol II termination.

At fixed FOS input vary HMOX1 cleavage for free XRN2 available
to ITS2 and FOS fragment processing. Count each cut once as free,
occupied or digested downstream material and separately once in the
upstream template lineage. Each occupied fragment retains one XRN2
until digestion. Nucleotides remain in fragment equivalents.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_star_pap as cleavage, l04_xrn2 as decay
from runs.nuclear_inventory import cell, nucleus


held = cell.stock(nucleus, "xrn2_bound_hmox1", U)
digested = cell.stock(nucleus, "xrn2_digested_hmox1", U)
parts: tuple[Component, ...] = (
    # Borrow FOS unit capture over 1 T and 2 T enzyme residence.
    decay.ProcessiveClearance(free=decay.xrn2, body=cleavage.fragment, bound=held,
                              digested=digested).named("xrn2_hmox1"),
)
start: dict[Stock, Quantity] = {held: 0 * U, digested: 0 * U}
