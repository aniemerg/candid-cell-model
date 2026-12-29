"""Conditional nodal contact on the existing surface Nav1.6 cohort.

Q6ZMI3 GO:0086080. Peripheral nerve studies (PMIDs 17485493 and
22009740) support extracellular gliomedin and axonal NF186 association.
Represent glial input as a supplied pulse of already shed, clustered
ectodomain in the local matrix. Resolve its availability at the contact,
not glial synthesis or proteolysis. Assume a pre-existing NF186 pool.
Use the surface index convention of l12_nav16. The retained ligand
remains extracellular and is never imported into cytosol.

One NF186 contact can mark one surface channel as locally clustered.
Assume indirect scaffolding and ignore gating state. The label counts a
subset of ready + open + late and never changes channel abundance or
current. Assume 1 T ligand delivery, 1/T capture at unit availability,
and 2 T mean retention. No electrical or spatial calibration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_fbll1 as labels, l12_nav16 as nav
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlialContact(Component):
    source = "Q6ZMI3. A finite contact patch receives released gliomedin."
    shed: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(occupied, capacity=ceiling * occupied, grant=proportional)
    delivery = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    arrive = flow(source=shed, target=ligand, rate=delivery * shed)
    bind = cycle(
        rate=binding * ligand * receptor,
        per_cycle=[spend(1, ligand), spend(1, receptor), form(1, occupied)],
    )
    leave = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, receptor), form(1, ligand)],
    )


class LigandAccess(Component):
    source = (
        "NF186 here and axonal NrCAM (l12_nrcam, PMID 16039564) both "
        "draw on contact gliomedin. Proportional grants under two pool "
        "turnovers per T, illustrative and binding only above that."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


class ChannelLocation(Component):
    source = "PMID 22009740. Count occupied contacts coincident with a delivered channel."
    occupied: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    clustered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = flow(
        source=occupied, target=clustered,
        rate=binding * occupied * labels.vacant.of(ready + opened + late, clustered),
    )
    detach = flow(source=clustered, target=occupied, rate=release * clustered)


shed = cell.stock(cytosol, "surface_shed_gldn", U)
ligand = cell.stock(cytosol, "surface_contact_gldn", U)
receptor = cell.stock(cytosol, "surface_nf186", U)
occupied = cell.stock(cytosol, "surface_nf186_gldn", U)
clustered = cell.stock(cytosol, "surface_nf186_gldn_nav16", U)
parts: tuple[Component, ...] = (
    GlialContact(shed=shed, ligand=ligand, receptor=receptor, occupied=occupied).named("gldn_glialcontact"),
    LigandAccess(pool=ligand).named("contact_gldn_access"),
    ChannelLocation(
        occupied=occupied, ready=nav.ready, opened=nav.opened, late=nav.late, clustered=clustered,
    ),
)
start: dict[Stock, Quantity] = {
    shed: 0 * U, ligand: 0 * U, receptor: 1 * U, occupied: 0 * U, clustered: 0 * U,
}
