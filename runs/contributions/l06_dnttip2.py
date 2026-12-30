"""DNTTIP2-mediated disposal competes with PAPD5 for the pooled spacer.

Human 90S structures (PMID 34516797) and human cell fragment analysis
(PMC13542088) support DNTTIP2 recruitment of MTR4 and DIS3-dependent
A'-A0 degradation. Approximate this fragment by a fraction of the existing
5' ETS equivalents, using the A1 clock already assigned to their release.
Kinetic partitioning represents unresolved spacer identities. No extra
cleavage of intact pre-rRNA. The shared RRP6 stock counts exosomes with
both nucleases as in l04_restrictor_caps. MTR4 occupancy and helicase
work are included in that service, with ATP buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions import l04_zcchc7 as ets
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class SpacerRecruitment(Component):
    source = (
        "Assume one adaptor and one exosome per fragment. Borrow 1/T "
        "digest and unit-pool recruitment from ZCCHC7. Joint demand "
        "ceilings follow RIOK2. No conversion of hepatocyte hours to T."
    )
    adaptor: Stock = reads_amount(U)
    spacer: Stock = reads_amount(U)
    exosome: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    fragments = share(spacer, capacity=ceiling * spacer, grant=proportional)
    factors = share(adaptor, capacity=ceiling * adaptor, grant=proportional)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    service = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=encounter * adaptor * spacer * exosome,
                    per_cycle=[spend(1, adaptor), spend(1, spacer), spend(1, exosome), form(1, occupied)])
    digest = cycle(rate=service * occupied,
                   per_cycle=[spend(1, occupied), form(1, adaptor), form(1, exosome), form(1, products)],
                   publish_extent=True)


free = cell.stock(nucleus, "available_dnttip2", U)
bound = cell.stock(nucleus, "dnttip2_mtr4_exosome_spacer", U)
parts: tuple[Component, ...] = (
    SpacerRecruitment(adaptor=free, spacer=ets.spacer, exosome=ets.rrp6,
                      occupied=bound, products=ets.cleared),
    synthesis(free, 0.025 * U / T, source="Assume replacement at processome-scale 0.25 U."),
    degradation(free, 0.1 / T, source="Borrow free exosome loss for free adaptor."),
)
start: dict[Stock, Quantity] = {free: 0.25 * U, bound: 0 * U}


# DNTTIP2 (UniProt Q5QJE6, GO:0032040) supplies the nucleus pool read by SpacerRecruitment.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_dnttip2 = measured_lifetime("DNTTIP2", free)
parts = life_dnttip2.renew(parts)
start.update(life_dnttip2.start)
expression_birth = expression_sources.replace_supply(
    parts, "DNTTIP2", life_dnttip2.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
