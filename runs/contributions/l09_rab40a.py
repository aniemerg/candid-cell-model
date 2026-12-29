"""RhoU partitions between protection and CRL5-dependent tagging.

Q8WXH6 RHEA:19669. PMID 26598620 supports Rab40A-CUL5-dependent
RhoU ubiquitination and kinase-independent protection by PAK4.
Model the plasma membrane pool from the cytosolic side. Assume
PAK4 bound to RhoU is withheld from CTNNB1 until dissociation.
Compare Ser675 marking at fixed RhoU and PAK4 input. Stop at
tagged RhoU. Its nucleotide occupancy is outside this tracer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_pak4 import active as pak4
from runs.contributions.l09_rab40b import Rab40Cycle, active, gtp, gdp, phosphate_c, donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RhoUProtection(Component):
    source = (
        "Assume 1:1 reversible protection with unit encounter "
        "scale and 2 T residence. No phosphorylation required."
    )
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    protect = cycle(rate=encounter * kinase * client,
                    per_cycle=[spend(1, kinase), spend(1, client), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, kinase), form(1, client)])


idle = cell.stock(cytosol, "membrane_exchange_ready_rab40a", U)
loaded = cell.stock(cytosol, "membrane_rab40a_gtp", U)
client = cell.stock(cytosol, "membrane_accessible_rhou", U)
bound = cell.stock(cytosol, "pak4_rhou", U)
marked = cell.stock(cytosol, "ubiquitinated_rhou", U)
# Transfer GTP gating and effective turnover scales from RAB40B
# as a hypothesis. Loaded RAB40A holds one GTP until hydrolysis.
route = Rab40Cycle(idle=idle, loaded=loaded, gtp=gtp, gdp=gdp, pi=phosphate_c,
                   ligase=active, client=client, donor=donor, marked=marked).named("rab40a_cycle")
protection = RhoUProtection(kinase=pak4, client=client, bound=bound)
parts: tuple[Component, ...] = (
    route, protection, Access(pool=idle).named("rab40a_access"),
    Access(pool=client).named("rhou_access"), Access(pool=pak4).named("pak4_access"),
    synthesis(idle, 0 * U / T, source="Optional membrane cohort."),
    degradation(idle, 0.1 / T, source="Borrow idle RAB40B 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (idle, loaded, client, bound, marked)}
