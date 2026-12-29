"""At equal MYO10 delivery compare NTN1 availability for DCC and
DSCAM with or without opposing surface RGMA. Count one occupied
NEO1-NTN1 pair and one RGMA per contact, three of each per cluster.
No claim about movement or force follows from receptor occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_neo1_motor import bound, NeoContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DualContact(NeoContact):
    source = (
        "Q96B86 and study associated with PDB 7NE1, NEO1-NET1-RGM "
        "co-occupancy and silencing with RGMA. Select RGMA arrival "
        "after NTN1 on a delivered receptor. Assume accessible GPI "
        "sites on an opposing membrane and reuse NEO1 netrin contact "
        "kinetics. No exchange of RGMA between cells."
    )


class TripleAssembly(Component):
    source = (
        "PDB 7NE1 associated ternary assembly study. Extrapolate "
        "RGM-family trimer of trimers to a clustered RGMA cohort. "
        "Treat assembly as one effective event at 1/T at unit input, "
        "including symmetry in the coefficient. Assume 4 T mean "
        "retention before redispersion to three individual contacts."
    )
    contact: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    join = cycle(rate=assemble * contact * contact * contact,
                 per_cycle=[spend(3, contact), form(1, cluster)], publish_extent=True)
    separate = cycle(rate=escape * cluster, per_cycle=[spend(1, cluster), form(3, contact)])


sites = cell.stock(cytosol, "opposing_rgma_sites", U)
contact = cell.stock(cytosol, "tip_neo1_ntn1_rgma", U)
cluster = cell.stock(cytosol, "tip_neo1_ntn1_rgma_trimer", U)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("neo1_ntn1_access"),
    Access(pool=contact).named("neo1_ntn1_rgma_access"),
    DualContact(receptor=bound, sites=sites, occupied=contact),
    TripleAssembly(contact=contact, cluster=cluster),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sites, contact, cluster)}
