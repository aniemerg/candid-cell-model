"""CPX-26417 and RefSeq Gene 4809. SNU13 binds U4 RNA.
Supply optional nuclear U4 with the complete heptameric Sm core
(SmB,D1,D2,D3,E,F,G). Reserve one SNU13 then one PRPF31, then a matched PRPF3
and PRPF4 allotment per U4 unit entering SART3-mediated pairing.
Treat the last commitment as availability for di-snRNP assembly,
without assigning exact protein arrival relative to U6 annealing.
Count committed partners through U4 recycling. Existing preloaded
U4 routes are independent inputs.

PMID 17412961, human Prp31:15.5K:U4 structure. Require a
composite RNA-protein binding site. Model stable incorporation
before either PRPF3/4 route as a simplifying order. Vary PRPF31
to compare SART3:U6 consumption and SNU13 retained on unfinished
cores. Count one PRPF31 per loaded core and completed particle.

Compare fixed SNU13 and U3 inputs with and without U4 cores for
NUFIP1 engagement and U4/U6 pairing. Count one SNU13 in held and
one per completion, one Sm core per supplied RNA, and equal
commitment of PRPF3 and PRPF4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_u46 import u4
from runs.contributions.l06_nufip1 import snu
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import synthesis, degradation
from runs.nuclear_inventory import cell, nucleus


class U4Recruitment(Component):
    source = "Borrow 1 T unit-partner capture from NUFIP1 and SmE placement."
    core: Stock = reads_amount(U)
    snu: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    prpf31: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=association * core * snu,
                 per_cycle=[move(1, core, held), spend(1, snu)])
    dock = cycle(rate=association * held * prpf31,
                 per_cycle=[move(1, held, loaded), spend(1, prpf31)])
    finish = cycle(rate=association * loaded * partners,
                   per_cycle=[move(1, loaded, particle), spend(1, partners)], publish_extent=True)


core = cell.stock(nucleus, "u4_sm_core", U)
held = cell.stock(nucleus, "u4_sm_snu13", U)
partners = cell.stock(nucleus, "available_prpf3_prpf4", U)
prpf31 = cell.stock(nucleus, "available_prpf31", U)
loaded = cell.stock(nucleus, "u4_sm_snu13_prpf31", U)
parts: tuple[Component, ...] = (
    Access(pool=prpf31).named("prpf31_access"),
    synthesis(prpf31, 0.05 * U / T, source="Assume supply balances free loss at unit reference."),
    degradation(prpf31, 0.05 / T, source="Borrow 20 T free lifetime from PPIH."),
    U4Recruitment(core=core, snu=snu, held=held, partners=partners, particle=u4,
                  prpf31=prpf31, loaded=loaded),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, held, loaded, partners)}
start[prpf31] = 1 * U


# PRPF31 (UniProt Q8WWY3) supplies the nucleus pool read by U4Recruitment.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_prpf31 = measured_lifetime("PRPF31", prpf31)
parts = life_prpf31.renew(parts)
start.update(life_prpf31.start)
expression_birth = expression_sources.replace_supply(
    parts, "PRPF31", life_prpf31.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
