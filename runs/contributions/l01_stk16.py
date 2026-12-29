"""R-HSA-9992689. Cytosolic face of Golgi-associated STK16.

PMID 28294156 Fig. 4g,h supports direct weak actin binding under
G and F conditions without detectable phosphorylation. Represent
one accessible ACTB equivalent per kinase, either monomer or exposed
filament subunit. No ATP debit or catalytic remodeling inferred.
Assume transient occupancy prevents other uses until dissociation.

At matched ACTB totals vary Golgi-facing STK16 and compare profilin
loading and Arp2/3 recruitment. Count each complex once toward STK16
and ACTB. Include the filament contact in polymer mass while hidden.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.destinations import filament
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiContact(TransContact):
    source = (
        "Assume low local access 0.2/(U T) matching PFN2 and 1 T "
        "residence in either form. No measured affinity ranking."
    )


free, globular, fibrous = states = tuple(cell.stock(cytosol, label, U) for label in (
    "golgi_facing_stk16", "stk16_globular_actb", "stk16_filament_actb",
))
parts: tuple[Component, ...] = (
    GolgiContact(receptor=free, sites=actb_protein, occupied=globular,
                 association=0.2 / (U * T), dissociation=1 / T).named("stk16_monomer"),
    GolgiContact(receptor=free, sites=filament, occupied=fibrous,
                 association=0.2 / (U * T), dissociation=1 / T).named("stk16_filament"),
    Access(pool=free).named("stk16_access"),
    synthesis(free, 0 * U / T, source="Optional mature Golgi-localized input."),
    degradation(free, 0.05 / T, source="Assume free lifetime of 20 T, bound protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
