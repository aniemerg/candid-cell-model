"""Protect existing Golgi-tethered microtubules during CCDC170 binding.

Q8IYT3, PMID 28687497 reports human CCDC170 association with
Golgi-region microtubules and stabilization. Use the CAMSAP2-bound
Golgi cohort as a location proxy. Assume local stabilization extends
tether residence without a direct CCDC170–CAMSAP2 interaction.
This describes a spatially selected subset only.

Compare available GM130–AKAP450 for gamma-ring recruitment with
matched CAMSAP2 and increasing local CCDC170. The occupied state
retains one entire preexisting tether, including its terminal dimer,
minus end and CAMSAP2. No second polymer footprint is subtracted.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_camsap2 import anchored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiTrackContact(TransContact):
    source = (
        "Assume 1/(U T) capture and 2 T residence as for Golgi tethering. "
        "Require dissociation before the tether can detach. Use cytosol "
        "for the cytoplasmic face of the Golgi."
    )


local = cell.stock(cytosol, "golgi_accessible_ccdc170", U)
held = cell.stock(cytosol, "ccdc170_golgi_camsap2_track", U)
parts: tuple[Component, ...] = (
    Access(pool=anchored).named("golgi_camsap2_access"),
    GolgiTrackContact(receptor=local, sites=anchored, occupied=held),
)
start: dict[Stock, Quantity] = {local: 0 * U, held: 0 * U}
