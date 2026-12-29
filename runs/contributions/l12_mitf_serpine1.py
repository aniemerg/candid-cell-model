"""R-HSA-9926492, PMIDs 33438577, 24443471 and 25803486.
Transfer the repressive direction from cell line expression and
binding data only where SERPINE1 and MITF-M are coexpressed. Treat
the occupied promoter as unavailable for productive CLOCK or SMAD
recruitment, without assigning a common physical binding motif.

At matched SMAD input compare secretory channel use and available
vitronectin as nuclear MITF changes. Add this state to both the
SERPINE1 site balance and the MITF dimer total.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l05_mitf import free
from runs.contributions.l07_serpine1 import vacant, PaiSite
from runs.nuclear_inventory import cell, nucleus


class PaiRepression(PaiSite):
    source = "Borrow CLOCK association 1/(U T) and release 0.5/T for a single silent footprint."


bound = cell.stock(nucleus, "serpine1_mitf_m", U)
parts: tuple[Component, ...] = (
    PaiRepression(free=free, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
