"""R-HSA-593672 and PMID 17237772. Select neuronal surface
neogenin instead of HJV-associated receptor in this pulse. Transfer
the DCC delivery hypothesis to the alternative MYO10 cargo NEO1.
Assume first NTN1 contact only at the tip, as for DCC.

At matched DCC compare free MYO10, DCC arrival and DSCAM occupancy
as neogenin varies. Loaded holds one motor. Tip-bound holds one
netrin contact. All three states add one receptor to NEO1 totals.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_myo10 import (
    DccContact, FilopodialTransit, motor, ligand, filament, atp_c, adp_c, phosphate_c,
)
from runs.contributions.l01_neo1 import neo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeoContact(DccContact):
    source = "Borrow DCC single-contact capture and residence to isolate competition without affinity bias."


loaded, tip, bound = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("myo10_neo1", "filopodial_neo1", "filopodial_neo1_ntn1")
)
parts: tuple[Component, ...] = (
    Access(pool=neo).named("neo1_surface_access"),
    Access(pool=loaded).named("myo10_neo1_access"),
    # l01_ntn3_neo1 binds netrin-3 to the same tip receptors.
    Access(pool=tip).named("filopodial_neo1_access"),
    NeoContact(receptor=neo, sites=motor, occupied=loaded).named("myo10_neo1_load"),
    FilopodialTransit(loaded=loaded, tip=tip, motor=motor, lattice=filament,
                      atp=atp_c, adp=adp_c, pi=phosphate_c).named("myo10_neo1_trip"),
    NeoContact(receptor=tip, sites=ligand, occupied=bound).named("neo1_ntn1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
