"""Partition PP1 onto SKA1 within assembled kinetochore contacts.

Q96BD8, PMID 26981768 reports PP1 recruitment via human Ska1
C-terminal domain. Use PPP1CA as a family representative during
mitosis with nuclear envelope open. Assume one available docking
opportunity per KMN-bound hexamer, leaving its other SKA1 copy
available for lattice engagement. No new substrate assignment.

Vary upstream SKA1 at matched total phosphatase. Compare PPP1CA
available for other regulators and free KMN after unloading. Bound
retains one phosphatase plus the complete KMN contact, including
two copies each of SKA1, SKA2 and primed SKA3. No additional
microtubule or catalytic subunit supply.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska3 import occupied
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KinetochorePhosphatase(TransContact):
    source = (
        "Borrow Ska recruitment 1/(U T) association and 2 T residence. "
        "Assume phosphatase release before hexamer departure."
    )


held = cell.stock(cytosol, "kmn_ska_ppp1ca", U)
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("kmn_ska_access"),
    KinetochorePhosphatase(receptor=occupied, sites=ppp1ca, occupied=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}
