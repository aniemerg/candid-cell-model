"""An additional metabotropic receptor input to GNA11 exchange.

Q13255 rows 397925-6 (IDA, glutamate receptor activity). PMID 42430471
reports one G protein per receptor dimer in glutamate-bound mGlu1-Gq
complexes with positive modulators. Borrow asymmetry, approximating the
Gq/11 branch with the shared GNA11 pool. No inference of membrane voltage
or of ligand affinity from modulator-stabilized structures.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_eaat2 import outside
from runs.contributions.l11_rgs3 import resting, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlutamateSignal(Component):
    source = (
        "Count one effective signaling occupancy per intact surface dimer "
        "without resolving second-site binding. One buffered receptor cohort "
        "repeatedly catalyzes exchange during the pulse. Assume half occupancy "
        "at 1 U bath glutamate and match l11_rgs3 activation at unit pools. "
        "GNA11-GTP then follows the existing hydrolysis and RGS3 reactions. "
        "The shared synthetic access limit accommodates two unit requests."
    )
    ligand: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    ligands = share(ligand, capacity=ceiling * ligand, grant=proportional)
    switches = share(resting, capacity=ceiling * resting, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    engage = cycle(rate=binding * free * ligand,
                   per_cycle=[spend(1, free), spend(1, ligand), form(1, occupied)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, free), form(1, ligand)])
    exchange = cycle(
        rate=activation * occupied * resting * donor,
        per_cycle=[spend(1, resting), spend(1, donor), form(1, active), form(1, released)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "surface_grm1_dimers", U)
occupied = cell.stock(cytosol, "glutamate_grm1", U)
signal = GlutamateSignal(ligand=outside, free=free, occupied=occupied,
                         resting=resting, active=active, donor=gtp, released=gdp)
parts: tuple[Component, ...] = (signal,)
# Add dimers alongside bath glutamate and GNA11-GDP. Include occupied
# in both the receptor and extracellular ligand balances.
start: dict[Stock, Quantity] = {free: 0 * U, occupied: 0 * U}
