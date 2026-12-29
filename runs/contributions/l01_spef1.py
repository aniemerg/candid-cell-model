"""SPEF1 protection of the growing central pair, Reactome R-HSA-9996183.

PMID 39677611 resolves ciliate tip organization and shows seam binding
and stabilization by the human SPEF1 CH domain in reconstitution.
Use the existing unbridged pair as an accessible nascent tip cohort.
Treat both seams together as one finite set of sites with matched SPEF1
sets. Molecular copy number unknown. Assume a protected tip must leave
this state before shrinkage or entry into the SPAG16 shaft cohort.
This timing approximation makes no claim of direct steric competition.

At fixed cargo compare tubulin return before SPAG16 arrival, then
bridge accumulation after adding linker. Include each protected segment
as two cargo units, one position and one SPEF1 set. Borrow C2a 1/(U T)
capture and 0.1/T release rates. CentralPair already allocates free pairs.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_c2a import CentralContact
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_spag16 import pair
from runs.nuclear_inventory import cell


class SeamProtection(CentralContact):
    source = __doc__


available = cell.stock(cilium, "spef1_seam_sets", U)
protected = cell.stock(cilium, "spef1_protected_central_tips", U)
parts: tuple[Component, ...] = (
    SeamProtection(segment=pair, partner=available, complex_pool=protected),
)
start: dict[Stock, Quantity] = {available: 0 * U, protected: 0 * U}
