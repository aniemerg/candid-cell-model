"""R-HSA-266303. Spherical HDL holds exchangeable C apolipoproteins.

PMID 4345202 (Havel 1973, healthy men after a fat meal): C
apolipoproteins, which carry the lipoprotein lipase activator,
move from HDL to triglyceride-rich lipoproteins. Activator content
of HDL fell by half and that of triglyceride-rich particles about
doubled, with no change in whole serum. HDL is a reservoir that
gives up and takes back these proteins. Reactome lists APOC2 and
APOC3 among the bound members and cites the review PMID 16968945.

Free apoC-II of l06_apoc2 and lipid-free apoC-III of l08_apoc3
partition reversibly onto offered HDL of l08_ildr1. The particle
is not used up, since several small apolipoproteins fit on one.

The free apolipoprotein is the partner that becomes limiting.
ApoC-II held on HDL is not available to license LPL, so triolein
lipolysis in l06_apoc2 falls until the reservoir releases it.
ApoC-III held on HDL does not block SR-BI sites in l08_apoc3, so
HDL docking and selective ester uptake rise. Both effects scale
with offered HDL. When SR-BI, CETP, PLTP or LCAT take particles,
less reservoir remains and more apolipoprotein is free.

ApoE is in the event but has no free pool here. It exists only on
remnant particles in l11_remnant, so it is left out and stays
unknown. Occupancy is dilute, with no ceiling per particle. Held
apolipoprotein stays held when its particle is docked elsewhere.

Compare LPL lipolysis and SR-BI occupancy at equal apoC-II and
apoC-III across offered HDL. Count each apolipoprotein in free,
HDL-held and its earlier bound forms. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_apoc2 import free as apoc2
from runs.contributions.l08_apoc3 import outside as apoc3
from runs.contributions.l08_ildr1 import hdl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReservoirPartition(Component):
    source = (
        "PMID 4345202 for reversible holding on HDL and its direction "
        "of release toward triglyceride-rich particles. No rate or "
        "affinity is transferred. Assume 1/(U T) loading per unit "
        "offered HDL and 0.5/T release, the unit association and 2 T "
        "dwell used for apoC-II on LPL in l06_apoc2, so 1 U HDL holds "
        "two thirds at rest. HDL is read and not consumed."
    )
    apo: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = flow(source=apo, target=held, rate=loading * apo * particle, publish_total=True)
    unload = flow(source=held, target=apo, rate=release * held)


held_c2 = cell.stock(cytosol, "hdl_held_apoc2", U)
held_c3 = cell.stock(cytosol, "hdl_held_apoc3", U)
# Release back to the free pool is no longer the only draw on either held
# pool: l08b_chylomicron_maturation hands them on to the secreted apoB48
# particle, which is the direction PMID 4345202 measured. Each held pool
# gets its one allocation policy here, with its declaration.
parts: tuple[Component, ...] = (
    ReservoirPartition(apo=apoc2, particle=hdl, held=held_c2).named("l08_hdl_apoc2_reservoir"),
    ReservoirPartition(apo=apoc3, particle=hdl, held=held_c3).named("l08_hdl_apoc3_reservoir"),
    Access(pool=held_c2).named("hdl_held_apoc2_access"),
    Access(pool=held_c3).named("hdl_held_apoc3_access"),
)
start: dict[Stock, Quantity] = {held_c2: 0 * U, held_c3: 0 * U}
