"""Chromaffin granule pulse. Compare DBH output and cytosolic
ascorbate at equal luminal radical input. Keep the DBH two-electron
product as DHA. Only an independently supplied one-electron radical
can enter this route. Each vitamin remains on its own membrane side.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_dbh import reduced, oxidized
from runs.contributions.l11_cyb561d2 import RadicalRecovery, inside, radical
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GranuleRecovery(RadicalRecovery):
    source = (
        "P49447 GO:0140575, PMID 3597367 bovine chromaffin cytochrome "
        "reconstitution supports mediated electron delivery for DBH. "
        "Assume luminal monodehydroascorbate as acceptor and cytosolic "
        "ascorbate as donor. Retain both hemes, buffer protons. Borrow "
        "CYB561D2 1/(U² T) transfer, 5/(U T) dismutation and 11/T "
        "allocation. No direct reduction of DBH or DHA."
    )


active = cell.stock(cytosol, "granule_holo_cyb561", U)
acceptor = cell.stock(cytosol, "granule_monodehydroascorbate", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U/T, source="Optional mature chromaffin granule CYB561 supply."),
    degradation(active, 0.1/T, source="Borrow CYB561D2 10 T lifetime."),
    GranuleRecovery(enzyme=active, donor=inside, spent=radical, acceptor=acceptor,
                    recovered=reduced, dha=oxidized).named("cyb561_granulerecovery"),
)
start: dict[Stock, Quantity] = {active: 0 * U, acceptor: 0 * U}
