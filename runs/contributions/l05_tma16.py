"""Q96EY4 PMID 32669547. Resolve a state-A-like nuclear interval
with TMA16 contacting 5S and immature 28S H39 on NMD3 particles.
Keep GTPBP4 until exit from this interval. Model TMA16 return at
the transition to export competence as an accounting boundary.
Structure does not establish the exact release time.

At equal remodeled sets vary free TMA16. Follow transient NMD3
retention, XPO1 use and LSG1 delivery. Each held particle contains
one TMA16, GTPBP4 and NMD3, and the existing rRNA set including
an implicit 5S if needed. Return one GTPBP4 and one TMA16 once,
passing NMD3 and the particle to the common export step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_ddx55 as ddx, l05_nmd3 as export
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class Tma16Alignment(Component):
    source = (
        "Assume concerted capture at 1/T for unit partners, 1 T "
        "delay at unit GTP and one hydrolysis as in DDX55 export."
    )
    free: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    gtpase: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    align = cycle(rate=association * particle * adapter * free,
                  per_cycle=[move(1, particle, held), spend(1, adapter), spend(1, free)])
    advance = cycle(rate=release * gtp * held,
                    per_cycle=[move(1, held, loaded), form(1, free), form(1, gtpase),
                               move(1, gtp, gdp), form(1, pi)], publish_extent=True)


free = cell.stock(nucleus, "free_tma16", U)
held = cell.stock(nucleus, "tma16_gtpbp4_nmd3_state_a", U)
# TMA16 (UniProt Q96EY4, GO:0030674) supplies the nucleus pool read by Tma16Alignment.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "TMA16", free, 0 * U / T,
    source='Optional nuclear TMA16 delivery.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    Tma16Alignment(free=free, particle=ddx.ready, adapter=ddx.adapter, held=held,
                   gtpase=ddx.late.active, loaded=export.loaded, gtp=ddx.donor.gtp,
                   gdp=ddx.donor.gdp, pi=ddx.ions.phosphate_c),
    Access(pool=free).named("tma16_access"),
    *expression_birth.parts,
    degradation(free, 0.1 / T, source="Match DDX55 free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
start.update(expression_birth.start)
