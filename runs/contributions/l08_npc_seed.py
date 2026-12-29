"""Link Ran-dependent Y availability to postmitotic channel completion.

CPX-873 lists pore members without resolving copy counts. Use Reactome
R-HSA-9615901 stoichiometry for the ELYS-bound subset. PMIDs 17098863
and 17235358 support chromatin recruitment. Compare TNPO1 masking and
XPOT crossing with different available ELYS at equal Y and downstream
membrane and NUP supplies. Omit kinetochore allocation in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_pom121 import chromatin
from runs.contributions.l08_ran_nup import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NuclearPoreSeeding(Component):
    source = (
        "Assume one chromatin opportunity per pore. Match the POM121 "
        "completion time of 1 T at one seed set of ELYS and Y complexes. "
        "Collapse partial occupancy into input-dependent completion. "
        "Allocate two free Y cohorts per T for masking and assembly."
    )
    sites: Stock = reads_amount(U)
    elys: Stock = reads_amount(U)
    y: Stock = reads_amount(U)
    seeded: Stock = reads_amount(U)
    completion = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(y, capacity=ceiling * y, grant=proportional)
    recruit = cycle(
        rate=completion * sites * (elys / (16 * U)) * (y / (32 * U)),
        per_cycle=[move(1, sites, seeded), spend(16, elys), spend(32, y)],
        publish_extent=True,
    )


sites = cell.stock(cytosol, "postmitotic_chromatin_pore_sites", U)
elys = cell.stock(cytosol, "free_ahctf1", U)
route = NuclearPoreSeeding(sites=sites, elys=elys, y=accessible, seeded=chromatin)
parts: tuple[Component, ...] = (route,)
# Include 32 Y and 16 ELYS per seed through anchoring, scaffold and channel.
start: dict[Stock, Quantity] = {sites: 0 * U, elys: 0 * U}
